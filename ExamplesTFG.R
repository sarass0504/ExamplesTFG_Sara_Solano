# ----------------------------------------------------------------------------
# ------------------------- CHAPTER 2 ----------------------------------------
# ----------------------------------------------------------------------------

# ---------------- Example: choice parameter h --------------------------------

# ----------------------- Ideal h ---------------------------------------------
data(airquality)
head(airquality)
x <- airquality$Wind
npden <- density(x, bw = "SJ")
h <- npden$bw; h

# --------------------- Research of different parameters h --------------------
bandwidths <- c(0.2 * h, 0.5*h, h, 6 * h, 12*h)
cols <- c("darkgreen", "yellow", "red", "blue", "purple")

pdf("different5_h.pdf", width = 7, height = 7)

plot(NULL, xlim = c(0, 25), ylim = c(0, 0.2),
     xlab = "x", ylab = "Density")

for (i in seq_along(bandwidths)) {
  lines(density(x, bw = bandwidths[i]),
        col = cols[i], lwd = 2)
}

# Plot density points
rug(x, col = "black", lwd = 1)

legend("topright",
       legend = paste("h =", round(bandwidths, 3)),
       col = cols, lwd = 2)

dev.off()


# ----------------------------------------------------------------------------
# ------------------------- CHAPTER 3 ----------------------------------------
# ----------------------------------------------------------------------------

# DATA: SALARY (OCTOBER 2022) IN SPAIN
library(readxl)
data <- read_excel("SALARIOS_EDAD_GENERO.xlsx")
dataset <- data[data$TIPOJOR == 1 & data$TIPOPAIS==1 & data$SALBASE != 0,]
dataset$SALMES <- as.numeric(dataset$SALBASE) + as.numeric(dataset$COMSAL) + as.numeric(dataset$EXTRAORM) + as.numeric(dataset$PHEXTRA)
dataset$WOMAN <- ifelse(dataset$SEXO == 6, 1, 0)
dataset$IRPFMES <- as.numeric(dataset$IRPFMES)
dataset <- dataset[c("SALMES", "WOMAN", "ANOS2", "IRPFMES")]
salary_women <- dataset[dataset$WOMAN == 1, "SALMES"]
salary_men <- dataset[dataset$WOMAN == 0, "SALMES"]

#Description of the data
salary <- as.numeric(dataset$SALMES)
length(salary)
mean(salary)
var(salary)
sd(salary)
median(salary)
max(salary)
min(salary)

irpf <- as.numeric(dataset$IRPFMES)
mean(irpf)
sd(irpf)

salwomen <- as.numeric(salary_women$SALMES)
length(salwomen)/length(salary)*100
salmen <- as.numeric(salary_men$SALMES)
length(salmen)/length(salary)*100

freq_ANOS2 <- table(dataset$ANOS2)
most_frequent_ANOS2 <- names(freq_ANOS2)[which.max(freq_ANOS2)]; most_frequent_ANOS2
n_most_frequent <- max(freq_ANOS2)
n_most_frequent / sum(freq_ANOS2) * 100

# ------------------------- Independent data ---------------------------------
# ------------- (Inference about the mean with known variance) ---------------

# ---------------------- Theoretical part ------------------------------------
sample <- as.numeric(salary_women$SALMES)
sigma <- sd(sample);sigma
alpha <- 0.05
x_bar <- mean(sample); x_bar
z1 <- qnorm(1 - alpha/2, lower.tail = FALSE); z1
z2 <- qnorm(alpha/2, lower.tail = FALSE); z2 #same as -z1
n <- length(sample); n
ci_inf <- x_bar - z2*sigma/sqrt(n)
ci_sup <- x_bar - z1*sigma/sqrt(n)
CI <- c(ci_inf, ci_sup);CI

sample2 <- as.numeric(salary_men$SALMES)
sigma2 <- sd(sample2);sigma2
alpha <- 0.05
x_bar2 <- mean(sample2); x_bar2
z1_2 <- qnorm(1 - alpha/2, lower.tail = FALSE); z1_2
z2_2 <- qnorm(alpha/2, lower.tail = FALSE); z2_2
n2 <- length(sample2); n2
ci_inf2 <- x_bar2 - z2_2*sigma2/sqrt(n2)
ci_sup2 <- x_bar2 - z1_2*sigma2/sqrt(n2)
CI2 <- c(ci_inf2, ci_sup2);CI2

# ----------------- Uniform bootstrap -----------------------------------------

set.seed(1)
B <- 1000
statistic_boot <- numeric(B)

for (k in 1:B) {
  resample <- sample(sample, n, replace = TRUE)
  x_bar_boot <- mean(resample)
  statistic_boot[k] <- sqrt(n) * (x_bar_boot - x_bar)/sigma
}

crit_point <- quantile(statistic_boot, c(alpha/2, 1 - alpha/2)); crit_point

#CI construction
ci_inf_boot <- x_bar - crit_point[2] * sigma/sqrt(n)
ci_sup_boot <- x_bar - crit_point[1] * sigma/sqrt(n)
CI_boot <- c(ci_inf_boot, ci_sup_boot)
names(CI_boot) <- paste0(100*c(alpha/2, 1-alpha/2), "%") # rev(names(IC_boot))
CI_boot

# -- save the image
pdf("Rplot_Uniform.pdf", width = 7, height = 7)

# Graph
d_boot <- density(statistic_boot)

x_seq <- seq(min(statistic_boot), max(statistic_boot), length.out = 500)
d_norm <- dnorm(x_seq)

y_max <- max(max(d_boot$y), max(d_norm)) * 1.1

hist(statistic_boot, freq = FALSE, main="",ylim = c(0, y_max))
lines(density(statistic_boot), lty = 2)
abline(v = crit_point, lty = 2)
curve(dnorm, lty = 1, add = TRUE)
abline(v = c(z1, z2), lty = 1)
dev.off()

# --------------------- Parametric Bootstrap ----------------------------------

set.seed(1)
B <- 1000
statistic_boot <- numeric(B)

for (k in 1:B) {
  resample <- rnorm(n, x_bar, sigma) #take random numbers from the estimated normal distribution
  x_bar_boot <- mean(resample)
  statistic_boot[k] <- sqrt(n) * (x_bar_boot - x_bar)/sigma
}

crit_point <- quantile(statistic_boot, c(alpha/2, 1 - alpha/2))
crit_point

# CI construction
ci_inf_boot <- x_bar - crit_point[2] * sigma/sqrt(n)
ci_sup_boot <- x_bar - crit_point[1] * sigma/sqrt(n)
CI_boot <- c(ci_inf_boot, ci_sup_boot)
names(CI_boot) <- paste0(100*c(alpha/2, 1-alpha/2), "%")
CI_boot

# -- save the image
pdf("Rplot_Parametric.pdf", width = 7, height = 7)

# Graph
hist(statistic_boot, freq = FALSE, main="")
lines(density(statistic_boot), lty = 2)
abline(v = crit_point, lty = 2)
curve(dnorm, lty = 1, add = TRUE)
abline(v = c(z1, z2), lty = 1)
dev.off()

# ------------------ Symmetric Bootstrap --------------------------------------

set.seed(1)
B <- 1000       
n <- length(sample)   
x_bar <- mean(sample)
alpha <- 0.05

# Symmetric Bootstrap Procedure
statistic_boot <- numeric(B)

for (k in 1:B) {
  # Generate U_i, V_i ~ U(0, 1)
  U <- runif(n)
  V <- runif(n)
  
  resample <- ifelse(V <= 0.5,
                     sample(sample, n, replace = TRUE),
                     2 * x_bar - sample(sample, n, replace = TRUE))
  
  x_bar_boot <- mean(resample)
  statistic_boot[k] <- sqrt(n) * (x_bar_boot - x_bar) / sigma
}

crit_point <- quantile(statistic_boot, c(alpha / 2, 1 - alpha / 2))
crit_point

# CI construction
ci_inf_boot <- x_bar - crit_point[2] * sigma / sqrt(n)
ci_sup_boot <- x_bar - crit_point[1] * sigma / sqrt(n)
CI_boot_sym <- c(ci_inf_boot, ci_sup_boot)
names(CI_boot_sym) <- paste0(100*c(alpha/2, 1-alpha/2), "%")
CI_boot_sym

# Graph
pdf("Rplot_Symmetric.pdf", width = 7, height = 7)
d_boot <- density(statistic_boot)

x_seq <- seq(min(statistic_boot), max(statistic_boot), length.out = 500)
d_norm <- dnorm(x_seq)

y_max <- max(max(d_boot$y), max(d_norm)) * 1.1

hist(statistic_boot, freq = FALSE, main="",
     xlab = "Statistic", ylab = "Density",  ylim = c(0, y_max))
lines(density(statistic_boot), lty = 2)
abline(v = crit_point, lty = 2)
curve(dnorm, lty = 1, add = TRUE)
abline(v = c(z1, z2), lty = 1)

dev.off()

# ----------------------- Smoothed Bootstrap ----------------------------------
set.seed(1)
B <- 1000
h <- (density(sample, bw="SJ"))$bw; h
statistic_boot <- numeric(B)
for (k in 1:B) {
  resample <- sample(sample, n, replace = TRUE)
  resamplesum <- resample + h * rnorm(n, 0, 1)
  x_bar_boot <- mean(resamplesum)
  statistic_boot[k] <- sqrt(n) * (x_bar_boot - x_bar)/sigma
}
crit_point <- quantile(statistic_boot, c(alpha/2, 1 - alpha/2)); crit_point

ci_inf_boot <- x_bar - crit_point[2] * sigma/sqrt(n)
ci_sup_boot <- x_bar - crit_point[1] * sigma/sqrt(n)
CI_boot <- c(ci_inf_boot, ci_sup_boot)
names(CI_boot) <- paste0(100*c(alpha/2, 1-alpha/2), "%")
CI_boot

# Graph
pdf("Rplot_Smoothed.pdf", width = 7, height = 7)

d_boot <- density(statistic_boot)

x_seq <- seq(min(statistic_boot), max(statistic_boot), length.out = 500)
d_norm <- dnorm(x_seq)

y_max <- max(max(d_boot$y), max(d_norm)) * 1.1

hist(statistic_boot, freq = FALSE, main = "",
     xlab = "Statistic", ylab = "Density", ylim = c(0, y_max))
lines(density(statistic_boot), lty = 2)
abline(v = crit_point, lty = 2)
curve(dnorm, lty = 1, add = TRUE)
abline(v = c(z1, z2), lty = 1)

dev.off()

# ----- Inference about multiple linear regression model coefficients --------
# ----------------------------------------------------------------------------

# ---------- Multidimensional uniform bootstrap, for random design) ----------
set.seed(1)
n <- nrow(dataset)
B <- 1000

# Original model
model <- lm(SALMES ~ WOMAN + ANOS2, data = dataset)
coef_original <- coef(model); coef_original # Adjust coefficients with original data
summary(model)

# Matrix to store bootstrap coefficients
coef_boot_case <- matrix(NA, nrow = B, ncol = length(coef_original))
colnames(coef_boot_case) <- names(coef_original)

# Bootstrap procedure
for (b in 1:B) {
  
  # Resample complete observations with replacement
  indices <- sample(1:n, size = n, replace = TRUE)
  data_boot <- dataset[indices, ]
  
  # Fit the same linear model to the bootstrap sample
  model_boot <- lm(SALMES ~ WOMAN + ANOS2, data = data_boot)
  
  # Store the estimated coefficients
  coef_boot_case[b, ] <- coef(model_boot)
  print(b)
}

se_case <- apply(coef_boot_case, 2, sd) # Bootstrap standard errors
ci_case <- apply(coef_boot_case, 2, quantile, probs = c(0.025, 0.975)) # Percentile confidence intervals

# Results
coef_original
se_case
ci_case
results_case <- data.frame(
  Estimate = coef_original,
  Bootstrap_SE = se_case,
  CI_2.5 = ci_case[1, ],
  CI_97.5 = ci_case[2, ]
)
results_case

# Plots
# Bootstrap distribution of beta_1
beta1_case <- as.numeric(coef_boot_case[, "WOMAN"])

pdf("Rplot_MultUnifBootReg.pdf", width = 10, height = 7)
# Histogram
par(mfrow = c(1, 2))
hist(beta1_case, probability = TRUE, main = "", xlab = "beta_1_star",
     col = "gray",border = "white", breaks=50)

x_vals <- seq(min(beta1_case), max(beta1_case), length.out = 100)

normal_density <- dnorm(x_vals, mean = mean(beta1_case), sd = sd(beta1_case))

lines(x_vals, normal_density, lwd = 2, col = "black")

# QQ-plot
qqnorm(beta1_case, main = "", xlab = "Theoretical quantiles", ylab = "Sample quantiles")
qqline(beta1_case, col = "red", lwd = 2)

dev.off()

# ---------------- Residual bootstrap, for fixed design ----------------------
set.seed(1)
n <- nrow(dataset)
B <- 1000

# Original model
model <- lm(SALMES ~ WOMAN + ANOS2, data = dataset)
coef_original <- coef(model); coef_original

# Fitted values and residuals from the original model
fitted_values <- fitted(model);
residuals_model <- residuals(model); 

# Matrix to store bootstrap coefficients
coef_boot_residual <- matrix(NA, nrow = B, ncol = length(coef_original))
colnames(coef_boot_residual) <- names(coef_original)

# Bootstrap procedure
for (b in 1:B) {
  
  # Resample residuals with replacement
  residuals_boot <- sample(residuals_model, size = n, replace = TRUE)
  
  # Construct a new bootstrap response variable
  sal_boot <- fitted_values + residuals_boot
  
  # Create a bootstrap dataset
  data_boot <- dataset
  data_boot$SALMES <- sal_boot
  
  # Fit the same linear model with fixed explanatory variables
  model_boot <- lm(SALMES ~ WOMAN + ANOS2, data = data_boot)
  
  # Store the estimated coefficients
  coef_boot_residual[b, ] <- coef(model_boot)
  print(b)
}

se_residual <- apply(coef_boot_residual, 2, sd) # Bootstrap standard errors
ci_residual <- apply(coef_boot_residual, 2, quantile, probs = c(0.025, 0.975)) # Percentile confidence intervals

# Results
coef_original
se_residual
ci_residual
results_residual <- data.frame(
  Estimate = coef_original,
  Bootstrap_SE = se_residual,
  CI_2.5 = ci_residual[1, ],
  CI_97.5 = ci_residual[2, ]
)

results_residual

# Plots
# Bootstrap distribution of beta_1
beta1_residual <- as.numeric(coef_boot_residual[, "WOMAN"])

pdf("Rplot_Residual.pdf", width = 10, height = 7)

# Histogram
par(mfrow = c(1, 2))
hist(beta1_residual, probability = TRUE, main = "", xlab = "beta_1_star",
     col = "gray",border = "white", breaks=50)

x_vals <- seq(min(beta1_residual), max(beta1_residual), length.out = 100)

normal_density <- dnorm(x_vals, mean = mean(beta1_residual), sd = sd(beta1_residual))

lines(x_vals, normal_density, lwd = 2, col = "black")

# QQ-plot
qqnorm(beta1_residual, main = "", xlab = "Theoretical quantiles", ylab = "Sample quantiles")
qqline(beta1_case, col = "red", lwd = 2)

dev.off()

# ---- Inference for the regression function using nonparametric regression ---
# -----------------------------------------------------------------------------

# ---------------------------- Wild bootstrap----------------------------------
library(KernSmooth)

# Prepare data
df <- dataset[dataset$SALMES > 0 & dataset$IRPFMES > 0,]
df <- df[is.finite(df$SALMES) & is.finite(df$IRPFMES),]

# Remove outliers
df <- df[df$SALMES >= quantile(df$SALMES, 0.01, na.rm = TRUE) &
    df$SALMES <= quantile(df$SALMES, 0.975, na.rm = TRUE) &
    df$IRPFMES >= quantile(df$IRPFMES, 0.01, na.rm = TRUE) &
    df$IRPFMES <= quantile(df$IRPFMES, 0.975, na.rm = TRUE),]

# Take a small sample
set.seed(123)
df_sample <- df[sample(seq_len(nrow(df)), size = min(1000, nrow(df))),]

x <- df_sample$SALMES
y <- df_sample$IRPFMES

n <- length(y)

h <- dpill(x, y) # main bandwidth h
g <- h * n^(-1/9 + 1/5) # pilot bandwidth, g >> h asymptotically

fit_h <- locpoly(x, y, bandwidth = h, degree = 0, gridsize = n) # Nadaraya-Watson estimator
m_h_xi <- approx(fit_h$x, fit_h$y, xout = x)$y # Nadaraya-Watson estimator evaluated at observed values

resid <- y - m_h_xi # residuals        

fit_g <- locpoly(x, y, bandwidth = g, degree = 0, gridsize = n) # same process with parameter g
m_g_xi <- approx(fit_g$x, fit_g$y, xout = x)$y

set.seed(1)
B <- 1000
n_pre <- length(fit_h$x)
fit_boot <- matrix(NA, nrow = n_pre, ncol = B) # one row per observed value Xi

for (b in 1:B) {

  # golden section bootstrap
  v <- sample(c((1 - sqrt(5)) / 2, (1 + sqrt(5)) / 2), n, replace = TRUE,
    prob = c((5 + sqrt(5)) / 10, 1 - (5 + sqrt(5)) / 10))
  
  eps_star <- resid * v # Bootstrap errors
  
  y_star <- m_g_xi + eps_star   # Bootstrap responses
  
  # Bootstrap Nadaraya-Watson estimator with bandwidth h
  fit_star <- locpoly(x, y_star, bandwidth = h, degree = 0, gridsize = n_pre)
  
  fit_boot[, b] <- fit_star$y
  print(b)
}

alpha <- 0.05

boot_se <- apply(fit_boot, 1, sd, na.rm = TRUE)

ci_lower <- fit_h$y - qnorm(0.975) * boot_se
ci_upper <- fit_h$y + qnorm(0.975) * boot_se

# Bootstrap bias
boot_mean <- apply(fit_boot, 1, mean, na.rm = TRUE)
bias <- boot_mean - fit_h$y

# Plot
pdf("Rplot_Wild.pdf", width = 10, height = 7)

plot(x, y, pch = 16, col = "gray", xlab = "SALARY", ylab = "IRPF", main = "")

ord <- order(fit_h$x)
lines(fit_h$x[ord], fit_h$y[ord], col = "black", lwd = 3)
lines(fit_h$x[ord], ci_lower[ord], col = "red", lty = 2)
lines(fit_h$x[ord], ci_upper[ord], col = "red", lty = 2)

# Bias-corrected estimator
lines(fit_h$x[ord], (fit_h$y - bias)[ord], col = "blue", lwd = 2)

legend("topleft", legend = c("NW estimator", "Wild Boot CI", "Bias"),
       col = c("black", "red", "blue"), lty = c(1, 2, 1),lwd = c(3, 1, 2), bty = "n")                  

dev.off()


# --------------- Smoothed bootstrap on the explanatory variable --------------

library(KernSmooth)

# Prepare data
df <- dataset[dataset$SALMES > 0 & dataset$IRPFMES > 0,]
df <- df[is.finite(df$SALMES) & is.finite(df$IRPFMES),]

# Remove outliers
df <- df[df$SALMES >= quantile(df$SALMES, 0.01, na.rm = TRUE) &
           df$SALMES <= quantile(df$SALMES, 0.975, na.rm = TRUE) &
           df$IRPFMES >= quantile(df$IRPFMES, 0.01, na.rm = TRUE) &
           df$IRPFMES <= quantile(df$IRPFMES, 0.975, na.rm = TRUE),]

# Take a small sample
set.seed(123)
df_sample <- df[sample(seq_len(nrow(df)), size = min(1000, nrow(df))),]

X <- df_sample$SALMES
Y <- df_sample$IRPFMES

n <- length(Y)

h <- dpill(X, Y) # of order n^(-1/5)
g <- h * n^(1/5 - 1/9)   # g asymptotically larger than h

# Nadaraya–Watson estimator (bandwidth h)
fit_h <- locpoly(X, Y, bandwidth = h, degree = 0, gridsize = n)

# Pilot estimator (bandwidth g)
fit_g <- locpoly(X, Y, bandwidth = g, degree = 0, gridsize = n)

n_pre <- length(fit_h$x)

# Smoothed bootstrap for X*
generate_X_star <- function() {
  I <- sample(1:n, n, replace = TRUE)
  Z <- rnorm(n) # Gaussian kernel
  X[I] + g * Z
}

# Conditional resampling of Y* | X*
generate_Y_star <- function(X_star) {
  Y_star <- numeric(length(X_star))
  for (i in seq_along(X_star)) {
    weights <- dnorm((X_star[i] - X) / g)
    weights <- weights / sum(weights)
    Y_star[i] <- sample(Y, size = 1, prob = weights)
  }
  Y_star
}

set.seed(1)
B <- 500
fit_boot <- matrix(NA, nrow = n_pre, ncol = B)

for (b in 1:B) {
  
  # Generate bootstrap sample
  X_star <- generate_X_star()
  Y_star <- generate_Y_star(X_star)
  
  # Bootstrap Nadaraya-Watson estimator (bandwidth h)
  fit_star <- locpoly(X_star, Y_star, bandwidth = h, degree = 0, gridsize = n_pre)
  
  fit_boot[, b] <- fit_star$y
  print(b)
}

boot_se <- apply(fit_boot, 1, sd, na.rm = TRUE)

ci_lower <- fit_h$y - qnorm(0.975) * boot_se
ci_upper <- fit_h$y + qnorm(0.975) * boot_se

# Plot
pdf("Rplot_SmoothedExplanatory.pdf", width = 10, height = 7)
plot(X, Y, pch = 16, col = "gray", xlab = "SALARY", ylab = "IRPF",
     ylim = c(min(ci_lower) - 1, max(ci_upper) + 1), xaxs = "i", yaxs = "i",
     main = "")

ord <- order(fit_h$x)
lines(fit_h$x[ord], fit_h$y[ord], col = "black", lwd = 3)
lines(fit_h$x[ord], ci_lower[ord], col = "red", lty = 2)
lines(fit_h$x[ord], ci_upper[ord], col = "red", lty = 2)

# Bias-corrected estimator
lines(fit_h$x[ord], (fit_h$y - bias)[ord], lwd = 2, col = "blue")

legend("topleft", legend = c("NW estimator", "Wild Boot CI", "Bias"),
       col = c("black", "red", "blue"), lty = c(1, 2, 1), lwd = c(3, 1, 2), bty = "n") 

dev.off()


# ----------------------------------------------------------------------------
# ------------------------- CHAPTER 4 ----------------------------------------
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
# ------ Monthly unemployment ratio by sex in Spain -> temporal series --------
# ----------------------------------------------------------------------------
install.packages(c("eurostat", "dplyr", "tidyr", "tseries", "zoo"))
library(eurostat)
library(dplyr)
library(tidyr)
library(tseries)

query_unemployment <- get_eurostat("une_rt_m", time_format = "date")
spain_unemployment <- query_unemployment %>%
  filter(geo == "ES",
         age == "TOTAL",
         unit == "PC_ACT", # Active population percentage
         s_adj == "SA", # Seasonally adjusted data
         sex %in% c("M", "F")) %>%
  select(TIME_PERIOD, sex, values)

# Ratio
unemployment_ratio <- spain_unemployment %>%
  pivot_wider(names_from = sex, values_from = values) %>%
  arrange(TIME_PERIOD) %>%
  mutate(ratio_F_M = F / M) %>%  
  drop_na()

# Convert into a temporal series
first_year <- as.numeric(format(min(unemployment_ratio$TIME_PERIOD), "%Y"))
first_month <- as.numeric(format(min(unemployment_ratio$TIME_PERIOD), "%m"))

unemployment_spain_ts <- ts(unemployment_ratio$ratio_F_M, start = c(first_year, first_month), frequency = 12)

#Plot
unemployment_spain_ts <- window(unemployment_spain_ts, start = c(2018, 1))
pdf("unemployment_ratio_Spain.pdf", width = 10, height = 7)
plot(unemployment_spain_ts, ylab = "Unemployment ratio (women / men)", xlab = "Year", 
     lwd = 2, col = "black", main = "")
mean_series <- mean(unemployment_spain_ts, na.rm = TRUE); mean_series
abline(h = mean_series, col = "red", lwd = 2, lty = 2); mean_series
dev.off()
print(unemployment_spain_ts)
adf.test(unemployment_spain_ts) # NOT STATIONARY!!

# ----------------------------------------------------------------------------
# Procedure to find a stationary series looking other countries and time windows
# ----------------------------------------------------------------------------

data_unemployment <- get_eurostat("une_rt_m", time_format = "date")

filter_data <- data_unemployment %>%
  filter(
    age == "TOTAL",
    unit == "PC_ACT",
    s_adj == "SA",
    sex %in% c("F", "M")
  ) %>%
  select(TIME_PERIOD, geo, sex, values)

# Ratio
unemployment_ratio <- filter_data %>%
  pivot_wider(names_from = sex, values_from = values) %>%
  arrange(geo, TIME_PERIOD) %>%
  mutate(
    ratio_F_M = F / M
  ) %>%
  drop_na(ratio_F_M)

# Function to prove the stationarity for each country
prove_country <- function(df_country) {
  
  df_country <- df_country %>% arrange(TIME_PERIOD)
  
  if (nrow(df_country) < 60) {
    return(NULL)
  }
  
  first_year <- as.numeric(format(min(df_country$TIME_PERIOD), "%Y"))
  first_month  <- as.numeric(format(min(df_country$TIME_PERIOD), "%m"))
  
  series <- ts(df_country$ratio_F_M, start = c(first_year, first_month), frequency = 12)
  
  adf_p <- tryCatch(adf.test(series)$p.value,error = function(e) NA)
  kpss_p <- tryCatch(kpss.test(series)$p.value, error = function(e) NA)
  
  data.frame(geo = unique(df_country$geo), begin = min(df_country$TIME_PERIOD),
    end = max(df_country$TIME_PERIOD), n = length(series), mean_series = mean(series, na.rm = TRUE),
    adf_pvalue = adf_p, kpss_pvalue = kpss_p)
}

# Apply test to each country
results <- unemployment_ratio %>%
  group_by(geo) %>%
  group_split() %>%
  lapply(prove_country) %>%
  bind_rows()

order_results <- results %>%
  arrange(adf_pvalue, desc(kpss_pvalue))

print(order_results)

# Select countries which passes stationarity tests
candidates <- results %>%
  filter(adf_pvalue < 0.05, kpss_pvalue > 0.05) %>%
  arrange(adf_pvalue, desc(kpss_pvalue))

country_example <- candidates$geo[2]; print(country_example)

# Final temporal series
series_df <- unemployment_ratio %>%
  filter(geo == country_example) %>%
  arrange(TIME_PERIOD)

first_year <- as.numeric(format(min(series_df$TIME_PERIOD), "%Y"))
first_month  <- as.numeric(format(min(series_df$TIME_PERIOD), "%m"))

unemployment_ts <- ts(series_df$ratio_F_M,start = c(first_year, first_month),frequency = 12) # Stationary temporal series

# Plot
pdf("unemployment_ratio_Switzerland.pdf", width = 10, height = 7)
plot(unemployment_ts,main = (""),xlab = "Year",ylab = "Unemployment ratio (women/men)",lwd = 2,col = "black")
abline(h = mean(unemployment_ts, na.rm = TRUE),col = "red",lty = 2)
dev.off()
# Final tests
adf.test(unemployment_ts) # STATIONARITY!!!
kpss.test(unemployment_ts)

# Description of the data
unemployment_values <- as.numeric(unemployment_ts)
n_obs <- length(unemployment_values); n_obs
mean_unemp <- mean(unemployment_values); mean_unemp
(mean_unemp-1)*100
var_unemp <- var(unemployment_values); var_unemp
sd_unemp <- sd(unemployment_values); sd_unemp
median_unemp <- median(unemployment_values); median_unemp
min_unemp <- min(unemployment_values); min_unemp
max_unemp <- max(unemployment_values); max_unemp
start_date <- start(unemployment_ts);start_date
end_date <- end(unemployment_ts);end_date

# ----------------------------------------------------------------------------
# ---------------------- Look for proper parameter p  ------------------------
# ----------------------------------------------------------------------------

best_p_arima <- function(series, max_p = 10, d = 0, criterion = "BIC", include_mean = TRUE) {
  
  library(TSA)
  effective_length <- length(series) - d
  
  results <- data.frame(p = 0:max_p,criterion_value = NA)
  
  for (p in 0:max_p) {
    fitted_model <- try(arimax(x = series, order = c(p, d, 0), include.mean = include_mean),silent = TRUE)
    
    if (class(fitted_model) == "try-error") {
      results$criterion_value[p + 1] <- NA
      next
    }
    
    number_of_parameters <- length(fitted_model$coef)
    
    if (criterion == "AIC") {
      value <- -2 * fitted_model$loglik + 2 * number_of_parameters
      
    } else if (criterion == "BIC") {
      value <- -2 * fitted_model$loglik + log(effective_length) * number_of_parameters
      
    } else if (criterion == "AICC") {
      value <- fitted_model$aic + 2 * (number_of_parameters + 1) * (number_of_parameters + 2) / (effective_length - number_of_parameters - 2)
      
    } else {
      stop("criterion must be 'AIC', 'BIC' or 'AICC'")
    }
    
    results$criterion_value[p + 1] <- value
  }
  
  results <- results[order(results$criterion_value), ]
  
  best_p <- results$p[1]
  
  cat("The best value of p for d =", d, "is:", best_p, "\n")
  
  return(results)
}

best_p_arima (unemployment_ts, max_p = 20, d = 0, criterion = "BIC", include_mean = TRUE)

# ------------------------------- Estimation ---------------------------------
# ----------------------------------------------------------------------------

# ------------- Algorithm 9 - Stine bootstrap PMSE for AR(p) -----------------

stine_pmse <- function(x, p, k = 1, B = 500, init = c("zero", "block")) {
  init <- match.arg(init) # check that the init chosen was one of the two options
  
  n <- length(x)
  if (n <= p + k) stop("Need n > p + k.")
  
  set.seed(1)
  
  # Step 1: estimate AR(p) coefficients (least squares method - via ARIMA CSS)
  fit <- arima(x, order = c(p, 0, 0), include.mean = TRUE, method = "CSS") #Adjust a model AR(p) to the series x
  phi_hat <- as.numeric(fit$coef[grep("^ar", names(fit$coef))]) #take the coefficients of the AR(p) model
  mu_hat <- if ("intercept" %in% names(fit$coef)) as.numeric(fit$coef["intercept"]) else 0 #take the intercept of the model that is the mean
  
  # Step 2: compute residuals a_hat_t
  # compute them explicitly for t = p+1,...,n
  a_hat <- rep(NA_real_, n) # only some position will be covered
  for (t in (p + 1):n) {
    pred_t <- mu_hat + sum(phi_hat * (x[(t - 1):(t - p)]-mu_hat))
    a_hat[t] <- x[t] - pred_t
  }
  a_hat <- a_hat[(p + 1):n] # length n-p
  
  # Step 3: center residuals and build empirical distribution
  a_hat_c <- a_hat - mean(a_hat)
  
  # Helper: sample bootstrap innovations i.i.d. from the empirical function of the centered residuals (for step 4)
  draw_bootres <- function(m) sample(a_hat_c, size = m, replace = TRUE)
  
  # Helper: initialize bootstrap series and generate next terms (for step 5)
  simulate_ar_from_innov <- function(a_star) {
    # a_star length = n + k
    x_star <- numeric(n + k)
    
    # initialize first p terms
    if (init == "zero") {
      x_star[1:p] <- 0
    } else {
      # randomly select an observed block of length p from original series
      start_idx <- sample(1:(n - p + 1), size = 1)
      x_star[1:p] <- x[start_idx:(start_idx + p - 1)]
    }
    
    # Generate recursively X*_t
    for (t in (p + 1):(n + k)) {
      x_star[t] <- mu_hat + sum(phi_hat * (x_star[(t - 1):(t - p)]-mu_hat)) + a_star[t]
    }
    x_star
  }
  
  # Bootstrap loop (Steps 4-7)
  sq_errors <- numeric(B)
  
  for (b in 1:B) {
    # Step 4: generate i.i.d. bootstrap residuals a*_t, t=1,...,n+k
    a_star <- draw_bootres(n + k)
    
    # Step 5: generate bootstrap series X*_1,...,X*_{n+k}
    x_star <- simulate_ar_from_innov(a_star)
    
    # Step 6: re-estimate AR(p) on bootstrap sample up to n and predict n+k
    fit_star <- arima(x_star[1:n], order = c(p, 0, 0),
                      include.mean = TRUE, method = "CSS")
    
    phi_star <- as.numeric(fit_star$coef[grep("^ar", names(fit_star$coef))])
    mu_star <- if ("intercept" %in% names(fit_star$coef)) as.numeric(fit_star$coef["intercept"]) else 0
    
    # k-step ahead prediction using bootstrap parameters and bootstrap history
    xhat_future <- x_star[1:n]  # start with observed bootstrap history
    # compute up to n+k
    for (j in 1:k) {
      t_now <- n + j
      # use last p values available
      last_p <- xhat_future[(t_now - 1):(t_now - p)]
      xhat_future[t_now] <- mu_star + sum(phi_star * (last_p - mu_star))
    }
    xhat_nk_star <- xhat_future[n + k]
    
    # Step 7: squared prediction error for this bootstrap world
    sq_errors[b] <- (xhat_nk_star - x_star[n + k])^2
  }
  
  pmse_star <- mean(sq_errors)
  
  list(pmse_star=pmse_star, sq_errors=sq_errors)
  
}


res <- stine_pmse(unemployment_ts, p = 4, k = 6, B = 1000, init = "block")
dens <- density(res$sq_errors)
res$pmse_star

pdf("Rplot_StineBoot.pdf", width = 10, height = 8)
hist(res$sq_errors,breaks = 30,probability = TRUE,main = "",xlab = "PMSE",ylab = "Density",ylim = c(0, max(dens$y) * 1.15))
lines(dens,col = "black",lwd = 2)
dev.off()

# -----------------------  Algorithm 10 - MBB --------------------------------
set.seed(12345)
mbb_resample <- function(x, b) {
  
  n <- length(x)
  if (b < 1 || b > n) stop("b must satisfy 1 <= b <= n.")
  
  # Step 1: k = ceil(n/b), q = n - b + 1
  k <- ceiling(n / b)
  q <- n - b + 1
  
  # Step 2: overlapping blocks B_{i,b}
  # store starting indices 1...q (blocks are x[i:(i+b-1)])
  starts <- 1:q
  
  # Step 3: draw k blocks uniformly with replacement
  I <- sample(starts, size = k, replace = TRUE)
  
  # Step 4: concatenate chosen blocks and keep first n values
  x_star_long <- unlist(lapply(I, function(i) x[i:(i + b - 1)]), use.names = FALSE)
  x_star <- x_star_long[1:n]
  
  x_star
}

# Bootstrap approximation error for the variance
mbb_var_error <- function(x, b, B = 500) {
  var_x <- var(x)
  
  errors <- numeric(B)
  sq_errors <- numeric(B)
  abs_errors <- numeric(B)
  boot_vars <- numeric(B)
  
  for (j in 1:B) {
    x_star <- mbb_resample(x, b = b)
    var_star <- var(x_star)
    
    boot_vars[j] <- var_star
    errors[j] <- var_star - var_x
    sq_errors[j] <- (var_star - var_x)^2
    abs_errors[j] <- abs(var_star - var_x)
  }
  
  list(
    original_var = var_x,
    boot_vars = boot_vars,
    errors = errors,
    sq_errors = sq_errors,
    abs_errors = abs_errors,
    mse_var = mean(sq_errors),
    mae_var = mean(abs_errors)
  )
}

b = round(sqrt(length(unemployment_ts)));b
x_star <- mbb_resample(unemployment_ts, b)
x_star_ts <- ts(x_star, start = start(unemployment_ts), frequency = frequency(unemployment_ts))

res_var <- mbb_var_error(unemployment_ts, b = 14, B = 1000)

res_var$original_var
mean(res_var$boot_vars)
res_var$original_var
res_var$mse_var
res_var$mae_var

pdf("Rplot_BlockBoot.pdf", width = 15, height = 5)

par(mfrow = c(1,3))

plot(unemployment_ts, ylab = "Unemployment rate (women/men)", xlab = "Year")
lines(x_star_ts, col = "red")

dens_boot_vars <- density(res_var$boot_vars)
hist(res_var$boot_vars,breaks = 30,probability = TRUE,main = "",
     xlab = "Bootstrap variances",ylab = "Density")
lines(dens_boot_vars,col = "black",lwd = 2)
abline(v = res_var$original_var,lty = 2)

dens_sq_errors <- density(res_var$sq_errors)
hist(res_var$sq_errors,breaks = 30,probability = TRUE,main = "",
     xlab = "Squared error of the variance",ylab = "Density")
lines(dens_sq_errors,col = "black",lwd = 2)

dev.off()


# ----------------  Algorithms 11 and 12 - Stationary Bootstrap ---------------

set.seed(1234)

#SB1
sb1_resample <- function(x, p) {
  
  n <- length(x)
  if (p < 0 || p > 1) stop("p must be in [0,1].")
  
  x_star <- numeric(n)
  
  # Step 1: draw first observation from empirical distribution
  j <- sample(1:n, size = 1)
  x_star[1] <- x[j]
  
  # Step 2: sequential generation
  for (i in 1:(n - 1)) {
    if (runif(1) < (1 - p)) {
      # continue block
      if (j < n) {
        j <- j + 1
      } else {
        j <- 1  # circular case
      }
    } else {
      # start new block
      j <- sample(1:n, size = 1)
    }
    x_star[i + 1] <- x[j]
  }
  
  x_star
}

# SB2
sb2_resample <- function(x, p) {
  
  n <- length(x)
  if (p <= 0 || p > 1) stop("p must be in (0,1].")
  
  x_star <- numeric(0)
  
  while (length(x_star) < n) {
    
    # Step 2: geometric block length
    L <- rgeom(1, prob = p) + 1  # geometric in R counts failures
    
    # Step 3: random starting index
    I <- sample(1:n, size = 1)
    
    # Step 1 (circular block definition)
    block_indices <- ((I - 1 + 0:(L - 1)) %% n) + 1 #add 1 because in R indexes start at 1
    block <- x[block_indices]
    
    x_star <- c(x_star, block) # concatenate what we had with the new block
  }
  
  # Keep first n observations
  x_star[1:n]
}

# Approximation error for the variance
sb_var_error <- function(x, p, B = 500, method = c("SB1", "SB2")) {
  method <- match.arg(method)
  
  var_x <- var(x)
  boot_vars <- numeric(B)
  sq_errors <- numeric(B)
  abs_errors <- numeric(B)
  
  for (j in 1:B) {
    if (method == "SB1") {
      x_star <- sb1_resample(x, p = p)
    } else {
      x_star <- sb2_resample(x, p = p)
    }
    
    boot_vars[j] <- var(x_star)
    sq_errors[j] <- (boot_vars[j] - var_x)^2
    abs_errors[j] <- abs(boot_vars[j] - var_x)
  }
  
  list(
    original_var = var_x,
    boot_vars = boot_vars,
    sq_errors = sq_errors,
    abs_errors = abs_errors,
    mse_var = mean(sq_errors),
    mae_var = mean(abs_errors)
  )
}

# Example
x_star1 <- sb1_resample(unemployment_ts, p = 0.2)
x_star2 <- sb2_resample(unemployment_ts, p = 0.2)

# Convert to temporal series for plotting
x_star1_ts <- ts(x_star1, start = start(unemployment_ts), frequency = frequency(unemployment_ts))
x_star2_ts <- ts(x_star2, start = start(unemployment_ts), frequency = frequency(unemployment_ts))

# Bootstrap approximation of the variance
res_sb1 <- sb_var_error(unemployment_ts, p = 0.2, B = 1000, method = "SB1")
res_sb2 <- sb_var_error(unemployment_ts, p = 0.2, B = 1000, method = "SB2")

res_sb1$original_var
mean(res_sb1$boot_vars)
res_sb2$original_var
mean(res_sb2$boot_vars)
res_sb1$mse_var
res_sb2$mse_var
res_sb1$mae_var
res_sb2$mae_var

pdf("Rplot_StationaryBoot.pdf", width = 15, height = 10)
par(mfrow = c(2,3))

# SB1
plot(unemployment_ts, ylab = "Unemployment ratio", xlab = "Year")
lines(x_star1_ts, col = "red")

dens_boot1 <- density(res_sb1$boot_vars)
hist(res_sb1$boot_vars,breaks = 30,probability = TRUE,main = " ",xlab = "Bootstrap variances",
     ylab = "Density")
lines(dens_boot1, col = "black", lwd = 2)
abline(v = res_sb1$original_var, lty = 2)

dens_sq1 <- density(res_sb1$sq_errors)
hist(res_sb1$sq_errors,breaks = 30,probability = TRUE,main = " ",
     xlab = "Squared error of the variance",ylab = "Density")
lines(dens_sq1, col = "black", lwd = 2)

# SB2
plot(unemployment_ts, ylab = "Unemployment ratio", xlab = "Year")
lines(x_star2_ts, col = "red")

dens_boot2 <- density(res_sb2$boot_vars)
hist(res_sb2$boot_vars,breaks = 30,probability = TRUE,main = " ",
     xlab = "Bootstrap variances",ylab = "Density")
lines(dens_boot2, col = "black", lwd = 2)
abline(v = res_sb2$original_var, lty = 2)

dens_sq2 <- density(res_sb2$sq_errors)
hist(res_sb2$sq_errors,breaks = 30,probability = TRUE,main = " ",
     xlab = "Squared error of the variance",
     ylab = "Density")
lines(dens_sq2, col = "black", lwd = 2)

dev.off()

# ------------------------------ Prediction ----------------------------------
# ----------------------------------------------------------------------------

# Algorithm 13 -  Backward-forward bootstrap for prediction in AR(p) models 

set.seed(1)
bf_boot <- function(x, p, k = 1) {
  
  n <- length(x)
  if (n <= p) stop("Need n > p.")
  if (k < 1) stop("k must be >= 1.")
  
  # estimate AR(p) on original data (phi_hat)
  fit <- arima(x, order = c(p, 0, 0), include.mean = TRUE, method = "CSS")
  phi_hat <- as.numeric(fit$coef[grep("^ar", names(fit$coef))])
  mu_hat  <- if ("intercept" %in% names(fit$coef)) as.numeric(fit$coef["intercept"]) else 0
  
  # Step 1: backward residuals e_i = X_i - mu_hat - sum phi_hat * X_{i+j}
  e_hat <- numeric(n - p)
  for (i in 1:(n - p)) {
    e_hat[i] <- (x[i] - mu_hat) - sum(phi_hat * (x[(i + 1):(i + p)]-mu_hat))
  }
  e_hat_c <- e_hat - mean(e_hat)
  
  # Step 2: sample backward bootstrap errors e_i^*
  e_star <- sample(e_hat_c, size = (n - p), replace = TRUE)
  
  # Step 3: generate backward bootstrap replicates X_1^*,...,X_n^*
  x_star <- numeric(n)
  x_star[(n - p + 1):n] <- x[(n - p + 1):n]  # fix last p observed values
  
  for (i in (n - p):1) {
    x_star[i] <- mu_hat + sum(phi_hat * (x_star[(i + 1):(i + p)]-mu_hat)) + e_star[i]
  }
  
  # Step 4: re-estimate AR(p) on bootstrap sample to get phi_star
  fit_star <- arima(x_star, order = c(p, 0, 0), include.mean = TRUE, method = "CSS")
  phi_star <- as.numeric(fit_star$coef[grep("^ar", names(fit_star$coef))])
  mu_star  <- if ("intercept" %in% names(fit_star$coef)) as.numeric(fit_star$coef["intercept"]) else 0
  
  # Step 5: forward residuals a_i = X_i - mu_hat - sum phi_hat * X_{i-j}
  a_hat <- numeric(n - p)
  idx <- 1
  for (t in (p + 1):n) {
    a_hat[idx] <- (x[t] - mu_hat) - sum(phi_hat * (x[(t - 1):(t - p)]-mu_hat))
    idx <- idx + 1
  }
  a_hat_c <- a_hat - mean(a_hat)
  
  # Step 6: sample forward bootstrap errors a_{n+1}^*,...,a_{n+k}^* 
  a_future <- sample(a_hat_c, size = k, replace = TRUE)
  
  # Step 7: generate forward bootstrap predictions X_{n+1}^*,...,X_{n+k}^*
  x_future <- numeric(k)
  
  for (j in 1:k) {
    # build vector of last p values needed for time n+j
    # combine last part of x_star and already generated future values
    past <- c(x_star, x_future[seq_len(j - 1)])
    # take last p observations before time n+j
    last_p <- rev(tail(past, p))
    x_future[j] <- mu_star + sum(phi_star * (last_p-mu_star)) + a_future[j]
  }
  
  list(
    x_star = x_star, # backward bootstrap replicate (length n)
    x_future = x_future, # forward bootstrap future values (length k)
    x_nk_star = x_future[k]  # X_{n+k}^*
  )
}

future_bf <- bf_boot(unemployment_ts, p = 4, k = 60)

last_real_value <- tail(unemployment_ts, 1)

predict_data <- c(last_real_value, future_bf$x_future)

future_ts <- ts(predict_data, start = end(unemployment_ts), frequency = frequency(unemployment_ts))

limit_y <- range(c(unemployment_ts, future_ts)) 
limit_x <- c(start(unemployment_ts)[1], end(future_ts)[1])

# means
mean_original <- mean(unemployment_ts)
mean_extended <- mean(c(unemployment_ts, future_bf$x_future))

pdf("Rplot_BackForwBoot.pdf", width = 10, height = 8)

plot(unemployment_ts, type = "l", col = "black", xlim = limit_x, ylim = limit_y,
     ylab = "Unemployment ratio", xlab = "Year", lwd = 1.5, main = "")

lines(future_ts, col = "red", lwd = 2)

# mean of original series
abline(h = mean_original, col = "blue", lwd = 2, lty = 2)

# mean of observed + predicted values
abline(h = mean_extended, col = "darkgreen", lwd = 2, lty = 3)

dev.off()

mean_original
mean_extended
mean_extended - mean_original

# ---  Algorithm 15 -  Forward bootstrap replication for AR(p) prediction ----
set.seed(1)
forward_boot <- function(x, p, k = 1) {
  
  n <- length(x)
  if (n <= p) stop("Need n > p.")
  if (k < 1) stop("k must be >= 1.")
  
  # Fit AR(p) on original data: X_t = mu + sum phi_j X_{t-j} + a_t
  fit <- arima(x, order = c(p, 0, 0), include.mean = TRUE, method = "CSS")
  phi_hat <- as.numeric(fit$coef[grep("^ar", names(fit$coef))])
  mu_hat  <- if ("intercept" %in% names(fit$coef)) as.numeric(fit$coef["intercept"]) else 0
  
  # Step 1: forward residuals a_hat_t for t = p+1,...,n, and center them
  a_hat <- rep(NA_real_, n)
  for (t in (p + 1):n) {
    a_hat[t] <- x[t] - (mu_hat + sum(phi_hat * (x[(t - 1):(t - p)]-mu_hat)))
  }
  a_hat <- a_hat[(p + 1):n]
  a_hat_c <- a_hat - mean(a_hat)
  
  # Step 2: bootstrap errors a*_{n+1},...,a*_{n+k}
  a_future <- sample(a_hat_c, size = k, replace = TRUE)
  
  # Step 3: generate future bootstrap replicates, fixing last p values to observed ones
  x_future <- numeric(k)
  for (j in 1:k) {
    past <- c(x, x_future[seq_len(j - 1)])
    last_p <- rev(tail(past, p))
    x_future[j] <- mu_hat + sum(phi_hat * (last_p-mu_hat)) + a_future[j]
  }
  
  list(
    x_future = x_future,
    x_nk_star = x_future[k]
  )
}

# Example

future <- forward_boot(unemployment_ts, p = 4, k = 60)

last_real_value <- tail(unemployment_ts, 1)
connect_data <- c(last_real_value, future$x_future)

future_ts <- ts(connect_data, start = end(unemployment_ts), frequency = frequency(unemployment_ts))

# Means
mean_observed <- mean(unemployment_ts)
mean_extended <- mean(c(unemployment_ts, future$x_future))

pdf("Rplot_ForwardBoot.pdf", width = 10, height = 8)

y_limits <- range(c(unemployment_ts, future$x_future))
x_limits <- c(start(unemployment_ts)[1], end(future_ts)[1] + 1)

plot(unemployment_ts, xlim = x_limits, ylim = y_limits, ylab = "Unemployment ratio", xlab = "Year", lwd = 1.5,
     main = "")

lines(future_ts, col = "red", lwd = 2)

# Mean of observed series
abline(h = mean_observed, col = "blue", lwd = 2, lty = 2)

# Mean of observed + predicted values
abline(h = mean_extended, col = "darkgreen", lwd = 2, lty = 3)

dev.off()

mean_observed
mean_extended
mean_extended - mean_observed

# ------  Algorithm 14 - Bootstrap prediction for ARI(p,d) process ----------
set.seed(1)
ari_boot <- function(x, p, d, k = 1) {
  n <- length(x)
  if (n <= p + d) stop("Need n > p + d.")
  
  # Step 1: difference d times 
  y <- diff(x, differences = d)
  
  # Step 2: apply backward-forward bootstrap to Y_t
  bf_y <- bf_boot(y, p = p, k = k)
  
  y_future <- bf_y$x_future
  
  # Step 3: integrate back d times
  x_future <- numeric(k)
  
  if (d == 1) {
    # X_{n+j} = X_{n+j-1} + Y_{n+j}
    last_x <- x[n]
    for (j in 1:k) {
      x_future[j] <- last_x + y_future[j]
      last_x <- x_future[j]
    }
  } else {
    # General case d > 1
    x_ext <- x
    y_ext <- bf_y$x_star
    
    for (j in 1:k) {
      new_y <- y_future[j]
      x_new <- x_ext[length(x_ext)] + new_y
      x_ext <- c(x_ext, x_new)
      x_future[j] <- x_new
    }
  }
  
  list(
    y_star = bf_y$x_star,
    y_future = y_future,
    x_future = x_future,
    x_nk_star = x_future[k]
  )
}

# Example: wage gap in Spain
# Download the data and construct the time series
install.packages(c("eurostat", "dplyr", "boot", "tseries"))
library(eurostat)
library(dplyr)
library(boot)
library(tseries)

query_data <- get_eurostat("sdg_05_20", time_format = "num")

wage_gap_spain <- query_data %>%
  filter(geo == "ES", nace_r2 == "B-S_X_O") %>% # Public and private sector
  select(TIME_PERIOD, values) %>%
  arrange(TIME_PERIOD)

wagegap_ts <- ts(wage_gap_spain$values, start = min(wage_gap_spain$TIME_PERIOD), frequency = 1)

print(wagegap_ts)
plot(wagegap_ts, main=" ", ylab="Percentage (%)", xlab="Year")
adf.test(wagegap_ts) #No stationary
acf(wagegap_ts)

diff_series <- diff(wagegap_ts)
adf.test(diff_series) # differentiating one time it is stationary, d=1
acf(diff_series)

length(wagegap_ts)
best_p_arima (wagegap_ts, max_p = 5, d = 1, criterion = "BIC", include_mean = TRUE)

# Apply ARI bootstrap
future <- ari_boot(wagegap_ts, p = 4, d = 1, k = 6)

future_values <- future$x_future # undo log transformation

last_real_value <- tail(wagegap_ts, 1)

connect_data <- c(as.numeric(last_real_value), future_values)

future_ts <- ts(connect_data, start = end(wagegap_ts), frequency = frequency(wagegap_ts))

y_limits <- range(c(wagegap_ts, future_values))
x_limits <- c(start(wagegap_ts)[1], end(future_ts)[1] + 1)

pdf("Rplot_ARIBoot.pdf", width = 12, height = 8)

plot(wagegap_ts, xlim = x_limits, ylim = y_limits, ylab = "Percentage (%)", xlab = "Year")

lines(future_ts, col = "red", lwd = 2)

dev.off()



# Algorithm 16 -  Bootstrap for prediction for general structure (Markov Case)
set.seed(1)

# define the Gaussian Kernel
Kh_gauss <- function(u, h) {
  # K_h(u) = (1/h) * K(u/h); where K is the pdf of a standard normal
  z <- u / h
  exp(-0.5 * z^2) / (h*sqrt(2*pi))
}

markov_boot_path_gauss <- function(x, k, h) {
  
  n <- length(x)
  if (k < 1) stop("k must be >= 1.")
  if (n <= k) stop("Need n > k.")
  if (h <= 0) stop("h must be > 0.")
  
  # Step 1: overlapping blocks of length k+1 exist for i = 1,...,n-k
  idx <- 1:(n - k)
  
  # Step 2: weights p_i proportional to K_h(X_n - X_i)
  w <- Kh_gauss(x[n] - x[idx], h = h)
  
  if (sum(w) <= 0) stop("All kernel weights are zero. Increase h.")
  
  p_hat <- w / sum(w)
  
  # Step 3: sample a block index I with prob p_hat and set X*_{n+k} = X_{I+k}
  I <- sample(idx, size = 1, prob = p_hat)
  
  # Future path: X_{I+1}, ..., X_{I+k}
  future_path <- x[(I + 1):(I + k)]
  
  list(
    future_path = future_path,
    I = I,
    p_hat = p_hat
  )
}

# Example
h <- sd(unemployment_ts) # bandwidth chosen as the sd of the series, so distances are scaled according to the natural variability of the data
k <- 60

res_markov <- markov_boot_path_gauss(unemployment_ts, k, h)
vec <- res_markov$future_path
# Means
mean_observed <- mean(unemployment_ts)
mean_extended <- mean(c(unemployment_ts, vec))

freq <- frequency(unemployment_ts)
last_time <- tail(time(unemployment_ts), 1)
future_times <- last_time + (1:k) / freq

pdf("Rplot_GeneralPredBootMarkov.pdf", width = 10, height = 8)

plot(unemployment_ts,xlim = c(start(unemployment_ts)[1], max(future_times)),
     ylim = range(c(unemployment_ts, vec, mean_observed, mean_extended)),
     ylab = "Unemployment ratio",xlab = "Year",lwd = 2,main = "")

lines(c(last_time, future_times),c(tail(unemployment_ts, 1), vec),
      col = "red",lwd = 2)

abline(h = mean_observed, col = "blue", lwd = 2, lty = 2)
abline(h = mean_extended, col = "darkgreen", lwd = 2, lty = 3)

dev.off()

mean_observed
mean_extended
mean_extended - mean_observed
