rm(list=ls())
# cat('\014')  # clears the RStudio console
#install.packages(c("knitr","kableExtra"), dependencies = TRUE)
library(tidyverse) 
library(tidyquant) 
library(timetk)
library(quantmod)
library(tseries)  
library(moments) 
library(gridExtra) 
library(rugarch)
library(zoo)
library(FinTS)
library(knitr)
library(kableExtra)


getSymbols("GLD", src = "yahoo", from = "2015-01-01", to = "2025-12-24", auto.assign = TRUE)  # sample used in the report
dir.create("tables", showWarnings = FALSE); dir.create("figures", showWarnings = FALSE)  # run from the repository root
GLD_adj <- Ad(GLD)
GLD_weekly <- to.weekly(GLD)       
GLD_weekly <- Ad(GLD_weekly)
ret_daily  <- na.omit(diff(log(GLD_adj)))
ret_weekly <- na.omit(diff(log(GLD_weekly)))

#Helper function to create a standardized ggplot
plot_series <- function(data, title, color_line = "black") {
  df <- data.frame(Date = index(data), Value = as.numeric(data))
  ggplot(df, aes(x = Date, y = Value)) +
    geom_line(color = color_line, linewidth = 0.6) +
    labs(title = title, x = "", y = "") +
    theme_minimal()
}
plot_hist_with_normal <- function(x, title) {
  df <- data.frame(x = as.numeric(x))
  mu <- mean(df$x); s <- sd(df$x)
  ggplot(df, aes(x = x)) +
    geom_histogram(aes(y = ..density..), bins = 80, fill = "gray80", color = "white") +
    stat_function(fun = dnorm, args = list(mean = mu, sd = s),
                  color = "red", linewidth = 0.6) +
    labs(title = title, x = "Log returns", y = "Density") +
    theme_minimal()
}

#daily panels
p1 <- plot_series(GLD_adj, "GLD Price (Daily Level)", "darkblue")

p2 <- plot_series(ret_daily, "GLD Log Returns (Daily)", "darkred")

p3 <- plot_hist_with_normal(ret_daily, "Daily Returns: Histogram (Red = Normal)")


fig1 <- grid.arrange(p1, p2, p3, ncol = 1)
ggsave(
  filename = "figures/Fig1_Daily_Price_Returns.pdf",
  plot = fig1,
  width = 8,
  height = 10
)

#weekly panels
pw1 <- plot_series(GLD_weekly, "GLD Price (Weekly Adjusted Close)", "darkblue")
pw2 <- plot_series(ret_weekly, "GLD Log Returns (Weekly)", "darkred")
pw3 <- plot_hist_with_normal(ret_weekly, "Weekly Returns: Histogram (Red = Normal)")

fig2 <- grid.arrange(pw1, pw2, pw3, ncol = 1)

ggsave(
  filename = "figures/Fig2_Weekly_Price_Returns.pdf",
  plot = fig2,
  width = 8,
  height = 10
)


# Autocorrelation
pdf("figures/Fig3_ACF_Returns.pdf", width = 8, height = 6)

par(mfrow = c(2,2), mar = c(4,4,4,1))
acf(as.numeric(ret_daily),  main = "ACF: Daily Returns")
acf(as.numeric(ret_daily)^2, main = "ACF: Daily Returns^2")
acf(as.numeric(ret_weekly), main = "ACF: Weekly Returns")
acf(as.numeric(ret_weekly)^2, main = "ACF: Weekly Returns^2")
par(mfrow = c(1,1))

dev.off()


#Ljung–Box tests
lb_d_ret  <- Box.test(as.numeric(ret_daily),  lag=20, type="Ljung-Box")
lb_d_sq   <- Box.test(as.numeric(ret_daily)^2, lag=20, type="Ljung-Box")
lb_w_ret  <- Box.test(as.numeric(ret_weekly), lag=10, type="Ljung-Box")
lb_w_sq   <- Box.test(as.numeric(ret_weekly)^2, lag=10, type="Ljung-Box")

print(lb_d_ret); print(lb_d_sq)
print(lb_w_ret); print(lb_w_sq)
#ARCH effects test
arch_d <- ArchTest(as.numeric(ret_daily), lags = 12)
arch_w <- ArchTest(as.numeric(ret_weekly), lags = 6)
print(arch_d)
print(arch_w)

#jarque-bera normality tests
jb_d <- jarque.bera.test(as.numeric(ret_daily))
jb_w <- jarque.bera.test(as.numeric(ret_weekly))
print(jb_d)
print(jb_w)

#Stationarity/unit roots
adf_price_d <- adf.test(as.numeric(GLD_adj))
adf_price_w <- adf.test(as.numeric(GLD_weekly))


adf_ret_d <- adf.test(as.numeric(ret_daily))
adf_ret_w <- adf.test(as.numeric(ret_weekly))

print(adf_price_d)
print(adf_price_w)
print(adf_ret_d)
print(adf_ret_w)


#summary moments, returns
mean_d <- mean(ret_daily)
mean_w <- mean(ret_weekly)
sd_d <- sd(ret_daily)
sd_w <- sd(ret_weekly)
skew_d <- skewness(ret_daily)
skew_w <- skewness(ret_weekly)
kurt_d <- kurtosis(ret_daily)
kurt_w <- kurtosis(ret_weekly)

one_sum <- tibble(
  Frequency = c("Daily", "Weekly"),
  N = c(length(ret_daily), length(ret_weekly)),
  Mean = c(mean_d, mean_w),
  SD = c(sd_d, sd_w),
  Skewness = c(skew_d, skew_w),
  Kurtosis = c(kurt_d, kurt_w),
  JB_pvalue = c(jb_d$p.value, jb_w$p.value),
  LjungBox_ret_p = c(lb_d_ret$p.value, lb_w_ret$p.value),
  LjungBox_sqret_p = c(lb_d_sq$p.value, lb_w_sq$p.value),
  ARCHLM_pvalue = c(arch_d$p.value, arch_w$p.value)) %>% 
  mutate(across(where(is.numeric), ~ round(.x, 6)))

print(one_sum)

#summary moments, prices
price_d <- GLD_adj
price_w <- GLD_weekly
price_sum <- tibble(
  Frequency = c("Daily", "Weekly"),
  N = c(length(price_d), length(price_w)),
  Start = c(as.character(start(price_d)), as.character(start(price_w))),
  End   = c(as.character(end(price_d)),   as.character(end(price_w))),
  Min   = c(min(as.numeric(price_d)), min(as.numeric(price_w))),
  Max   = c(max(as.numeric(price_d)), max(as.numeric(price_w))),
  Mean  = c(mean(as.numeric(price_d)), mean(as.numeric(price_w))),
  SD    = c(sd(as.numeric(price_d)),   sd(as.numeric(price_w)))
) %>%
  mutate(across(c(Min, Max, Mean, SD), ~ round(.x, 4)))
print(price_sum)
#table format
price_tab <- price_sum %>%
  mutate(
    Min  = sprintf("%.2f", Min),
    Max  = sprintf("%.2f", Max),
    Mean = sprintf("%.4f", Mean),
    SD   = sprintf("%.4f", SD)
  )
fmt_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
}

ret_tab <- one_sum %>%
  mutate(
    Mean = sprintf("%.6f", Mean),
    SD   = sprintf("%.6f", SD),
    Skewness = sprintf("%.3f", Skewness),
    Kurtosis = sprintf("%.3f", Kurtosis),
    JB_pvalue = fmt_p(JB_pvalue),
    LjungBox_ret_p = fmt_p(LjungBox_ret_p),
    LjungBox_sqret_p = fmt_p(LjungBox_sqret_p),
    ARCHLM_pvalue = fmt_p(ARCHLM_pvalue)
  )
if (!dir.exists("tables")) dir.create("tables")
price_latex <- kable(
  price_tab,
  format = "latex",
  booktabs = TRUE,
  caption = "Summary Statistics of GLD Prices",
  label = "tab:prices",
  align = "lccccccc",
  escape = FALSE
) %>%
  kable_styling(latex_options = c("hold_position")) %>%
  footnote(
    general = "Prices are adjusted closing prices. Weekly prices are weekly closes obtained by aggregating adjusted daily prices.",
    threeparttable = TRUE
  )

writeLines(price_latex, "tables/table_prices.tex")
returns_latex <- kable(
  ret_tab %>% select(Frequency, N, Mean, SD, Skewness, Kurtosis,
                     JB_pvalue, LjungBox_ret_p, LjungBox_sqret_p, ARCHLM_pvalue),
  format = "latex",
  booktabs = TRUE,
  caption = "Summary Statistics and Stylized Facts of GLD Returns",
  label = "tab:returns",
  align = "lccccccccc",
  col.names = c("Freq.", "N", "Mean", "SD", "Skew", "Kurt",
                "JB p", "LB($r$) p", "LB($r^2$) p", "ARCH p"),
  escape = FALSE
) %>%
  kable_styling(latex_options = c("hold_position")) %>%
  footnote(
    general = "JB is the Jarque--Bera normality test. LB($r$) and LB($r^2$) are Ljung--Box tests on returns and squared returns. ARCH is the Engle ARCH LM test. Entries are p-values.",
    threeparttable = TRUE
  )

writeLines(returns_latex, "tables/table_returns.tex")








