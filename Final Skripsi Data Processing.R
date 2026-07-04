# ============================================================
# APPENDIX: R CODE FOR PANEL DATA ANALYSIS
# The Impact of ESG Disclosure on Profitability and Firm Value
# ============================================================

# Install packages (jalankan sekali, lalu komentari)
# install.packages("plm")
# install.packages("tidyverse")
# install.packages("psych")
# install.packages("lmtest")

library(tidyverse)
library(plm)
library(psych)
library(lmtest)

# ============================================================
# 1. LOAD & PREP DATA
# ============================================================
df <- read.csv("READY_removeoutlier.csv")

df <- df %>% fill(Company_ID, .direction = "down")

pdata <- pdata.frame(df, index = c("Company_ID", "Year"))

pdim(pdata)
anyDuplicated(index(pdata))

# ============================================================
# 2. DESCRIPTIVE STATISTICS
# ============================================================
vars <- c("ESG_DI", "ROA", "ROE", "Tobins_Q", "SIZE", "LEV")

desc <- df %>%
  select(all_of(vars)) %>%
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Value") %>%
  group_by(Variable) %>%
  summarise(
    N        = n(),
    Minimum  = min(Value),
    Maximum  = max(Value),
    Mean     = mean(Value),
    Std_Dev  = sd(Value),
    Skewness = mean((Value - mean(Value))^3) / sd(Value)^3,
    Kurtosis = mean((Value - mean(Value))^4) / sd(Value)^4 - 3,
    .groups  = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~round(., 5))) %>%
  slice(match(vars, Variable))

print(desc, n = Inf)

# ============================================================
# 3. PEARSON CORRELATION MATRIX
# ============================================================
df_cor <- df[, vars]
cor_result <- corr.test(df_cor, method = "pearson")

r   <- round(cor_result$r, 3)
p   <- cor_result$p

stars <- ifelse(p < 0.001, "***",
                ifelse(p < 0.01,  "**",
                       ifelse(p < 0.05,  "*", "")))

r_fmt <- apply(r, c(1,2), function(x) formatC(x, format = "f", digits = 3))

cor_table <- matrix(paste0(r_fmt, stars), nrow = nrow(r_fmt),
                    dimnames = dimnames(r_fmt))
cor_table[upper.tri(cor_table)] <- ""
diag(cor_table) <- "1.000"

print(cor_table)

# ============================================================
# 4. PANEL MODEL SELECTION
# ============================================================

# --- ROA ---
pool_roa <- plm(ROA ~ ESG_DI + SIZE + LEV, data = pdata, model = "pooling")
fe_roa   <- plm(ROA ~ ESG_DI + SIZE + LEV, data = pdata, model = "within")
re_roa   <- plm(ROA ~ ESG_DI + SIZE + LEV, data = pdata, model = "random")

cat("\n===== ROA: CHOW TEST =====\n");   pFtest(fe_roa, pool_roa)
cat("\n===== ROA: HAUSMAN TEST =====\n"); phtest(fe_roa, re_roa)
cat("\n===== ROA: LM TEST =====\n");     plmtest(pool_roa, type = "bp")

# --- ROE ---
pool_roe <- plm(ROE ~ ESG_DI + SIZE + LEV, data = pdata, model = "pooling")
fe_roe   <- plm(ROE ~ ESG_DI + SIZE + LEV, data = pdata, model = "within")
re_roe   <- plm(ROE ~ ESG_DI + SIZE + LEV, data = pdata, model = "random")

cat("\n===== ROE: CHOW TEST =====\n");   pFtest(fe_roe, pool_roe)
cat("\n===== ROE: HAUSMAN TEST =====\n"); phtest(fe_roe, re_roe)
cat("\n===== ROE: LM TEST =====\n");     plmtest(pool_roe, type = "bp")

# --- Tobin's Q ---
pool_tbq <- plm(Tobins_Q ~ ESG_DI + SIZE + LEV, data = pdata, model = "pooling")
fe_tbq   <- plm(Tobins_Q ~ ESG_DI + SIZE + LEV, data = pdata, model = "within")
re_tbq   <- plm(Tobins_Q ~ ESG_DI + SIZE + LEV, data = pdata, model = "random")

cat("\n===== Tobins_Q: CHOW TEST =====\n");   pFtest(fe_tbq, pool_tbq)
cat("\n===== Tobins_Q: HAUSMAN TEST =====\n"); phtest(fe_tbq, re_tbq)
cat("\n===== Tobins_Q: LM TEST =====\n");     plmtest(pool_tbq, type = "bp")

# ============================================================
# 5. DIAGNOSTIC TESTS — SEBELUM TRANSFORMASI
# ============================================================
diagnose <- function(model, label) {
  cat("\n", strrep("=", 50), "\n")
  cat("MODEL:", label, "\n")
  cat(strrep("=", 50), "\n")
  cat("\n[1] NORMALITY — Shapiro-Wilk\n");       print(shapiro.test(residuals(model)))
  cat("\n[2] HETEROSCEDASTICITY — Breusch-Pagan\n"); print(bptest(model))
  cat("\n[3] AUTOCORRELATION — Breusch-Godfrey\n");  print(pbgtest(model))
}

diagnose(re_roa, "ROA — REM")
diagnose(re_roe, "ROE — REM")
diagnose(re_tbq, "Tobin's Q — REM")

# ============================================================
# 6. LN TRANSFORMATION
# ============================================================

# Percobaan awal ROE: shift +0.1 → normality memburuk, tidak digunakan
# df$LN_ROE <- log(df$ROE + 0.1)
# shapiro.test(residuals(plm(LN_ROE ~ ESG_DI + SIZE + LEV, data=pdata, model="random")))

# Transformasi final: log1p(ROE) = log(1 + ROE)
df$LN_ROE2 <- log1p(df$ROE)
df$LN_TBQ  <- log(df$Tobins_Q)
pdata <- pdata.frame(df, index = c("Company_ID", "Year"))

re_roa    <- plm(ROA     ~ ESG_DI + SIZE + LEV, data = pdata, model = "random")
re_lnroe2 <- plm(LN_ROE2 ~ ESG_DI + SIZE + LEV, data = pdata, model = "random")
re_lntbq  <- plm(LN_TBQ  ~ ESG_DI + SIZE + LEV, data = pdata, model = "random")

# ============================================================
# 7. DIAGNOSTIC TESTS — SETELAH TRANSFORMASI
# ============================================================
diagnose(re_roa,    "ROA — REM (tidak ditransformasi)")
diagnose(re_lnroe2, "ROE — REM + log1p transformation")
diagnose(re_lntbq,  "Tobin's Q — REM + LN transformation")

# ============================================================
# 8. FINAL REGRESSION — REM + DRISCOLL-KRAAY SE
# ============================================================
cat("\n===== FINAL: ROA — REM + D-K SE =====\n")
coeftest(re_roa,    vcov = vcovSCC(re_roa,    method = "arellano", maxlag = 2))

cat("\n===== FINAL: ROE log1p — REM + D-K SE =====\n")
coeftest(re_lnroe2, vcov = vcovSCC(re_lnroe2, method = "arellano", maxlag = 2))

cat("\n===== FINAL: Tobin's Q LN — REM + D-K SE =====\n")
coeftest(re_lntbq,  vcov = vcovSCC(re_lntbq,  method = "arellano", maxlag = 2))

# ============================================================
# 9. MODEL SUMMARY (R-SQUARED)
# ============================================================
summary(re_roa)
summary(re_lnroe2)
summary(re_lntbq)