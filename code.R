# Read data
demand_data <- read_csv("SCS_demand_modelling.csv")
temp_data <- read_csv("SCS_hourly_temp.csv")

# Load required packages
library(tidyverse)
library(lubridate)
library(broom)
library(knitr)
library(kableExtra)
library(tidyr)
library(dplyr)
library(GGally)
library(reshape2)
library(htmltools)


# 1. ---Data preprocessing ----
# Custom ggplot theme
theme_custom <- function(base_size = 12) {
  theme_bw(base_size) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          panel.grid.minor = element_blank())
}
invisible(str(demand_data))  # Check the structure of the data
invisible(str(temp_data))    
invisible(sum(is.na(demand_data)))  # Check for missing values
invisible(sum(is.na(temp_data)))    

# Data preparation: Convert wdayindex, monthindex and year to factors 
demand_data$wdayindex <- as.factor(demand_data$wdayindex)
demand_data$monthindex <- as.factor(demand_data$monthindex)
demand_data$year <- as.factor(demand_data$year)
sum(is.na(demand_data)) # Check for missing values in the data (ensure there are no NAs)

# Models
mod_M0 <- lm(demand_gross ~ wind + solar_S + temp + wdayindex + monthindex , data = demand_data)
mod_improved1 <- lm(demand_gross ~ wind + solar_S + temp  + wdayindex + monthindex + year, data = demand_data)
mod_improved2 <- lm(demand_gross ~ wind + solar_S + I(temp^2) + wdayindex + monthindex + year, data = demand_data)
mod_improved3 <- lm(demand_gross ~ wind + solar_S + I(temp^2) + wdayindex + monthindex + year + TE, data = demand_data)
mod_improved4 <- lm(demand_gross ~ wind + solar_S + I(temp^2) + wdayindex + monthindex + year + TO, data = demand_data)

# Improved Model 5: Add lag variables (lag 1, lag 2, lag 3)
demand_data$lag_demand_1 <- lag(demand_data$demand_gross, 1)
demand_data$lag_demand_2 <- lag(demand_data$demand_gross, 2)
demand_data$lag_demand_3 <- lag(demand_data$demand_gross, 3)
# Remove missing values caused by lag variables
demand_data_cleaned_lag <- na.omit(demand_data)
# Fit regression model with lag variables and other predictors
mod_improved5 <- lm(demand_gross ~ lag_demand_1 + lag_demand_2 + lag_demand_3 + wind + solar_S + I(temp^2) + wdayindex + monthindex + year + TE, data = demand_data_cleaned_lag)

# Extract tidy model summaries with confidence intervals
tidy_M0 <- tidy(mod_M0, conf.int = TRUE)
tidy_I1 <- tidy(mod_improved1, conf.int = TRUE)
tidy_I2 <- tidy(mod_improved2, conf.int = TRUE)
tidy_I3 <- tidy(mod_improved3, conf.int = TRUE)
tidy_I4 <- tidy(mod_improved4, conf.int = TRUE)
tidy_I5 <- tidy(mod_improved5, conf.int = TRUE)

# Combine all model outputs into one table
all_tidy <- dplyr::bind_rows(
  M0         = tidy_M0,
  Improved1  = tidy_I1,
  Improved2  = tidy_I2,
  Improved3  = tidy_I3,
  Improved4  = tidy_I4,
  Improved5  = tidy_I5,
  .id = "Model"  
)

# Output: side-by-side model comparison table
all_tidy %>%
  kbl(
    caption = "<b>Side-by-Side Model Comparison (Estimates & 95% CI)</b>",
    digits = 3,
    booktabs = TRUE,
    escape = FALSE
  ) %>%
  kable_styling(full_width = FALSE, position = "center", latex_options = "hold_position") %>%
  column_spec(1:7, width = "4cm")

# Extract Adjusted R-squared for each model
model_summaries <- bind_rows(
  glance(mod_M0),
  glance(mod_improved1),
  glance(mod_improved2),
  glance(mod_improved3),
  glance(mod_improved4),
  glance(mod_improved5),
  .id = "Model_ID"
)

## ------Exploratory analysis--------

# Plot 1: Demand vs Temperature
plot_temp_vs_demand <- function() {
  ggplot(demand_data, aes(x = temp, y = demand_gross)) +
    geom_point(alpha = 0.3, color = "darkred") +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    labs(title = "Scatterplot of Demand vs Temperature",
         x = "Temperature (°C)", y = "Gross Demand (MW)") +
    theme_custom()
}

# Plot 2: Annual Demand Trends by Month
plot_yearly_trend <- demand_data %>%
  filter(monthindex %in% c(0, 1, 2, 10, 11)) %>%
  mutate(
    year = as.numeric(as.character(year)),
    monthindex = factor(monthindex, 
                        levels = c(0, 1, 2, 10, 11),
                        labels = c("Jan", "Feb", "Mar", "Nov", "Dec"))
  ) %>%
  group_by(year, monthindex) %>%
  summarise(avg_demand = mean(demand_gross, na.rm = TRUE), .groups = "drop") %>%
  ggplot(aes(x = year, y = avg_demand, color = monthindex)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.5) +
  scale_color_brewer(palette = "Set1",
                     labels = c("Jan", "Feb", "Mar", "Nov", "Dec")) +
  labs(title = "Monthly Demand Trends (1991-2015)",
       x = "Year", 
       y = "Average Demand (MW)",
       color = "Month") +
  theme_custom()

# Plot 3: Pairwise plot and correlation matrix
plot_pairwise_corr <- demand_data %>%
  select(demand_gross, temp, wind, solar_S) %>%
  ggpairs(title = "Pairwise Plots and Correlation Matrix")


# ==== Model fitting and cross-validation results====

model_list <- list(
  "Baseline" = mod_M0,
  "Model 1 Improved" = mod_improved1,
  "Model 2 Improved" = mod_improved2,
  "Model 3 Improved" = mod_improved3,
  "Model 4 Improved" = mod_improved4,
  "Model 5 Improved" = mod_improved5
)
assign("models", model_list, envir = .GlobalEnv)

# Create model names (for display in table)
model_names <- names(model_list)

# Extract model performance metrics
model_comparison_df <- purrr::map_dfr(model_list, ~ {
  data.frame(
    AIC = AIC(.x),
    MAE = mean(abs(.x$residuals)),
    RMSE = sqrt(mean(.x$residuals^2)),
    R.squared = summary(.x)$adj.r.squared,
    ANOVA.p.value = signif(anova(.x)$`Pr(>F)`[1], 3)
  )
}, .id = "Model")

# Enhanced residual diagnostic plot using ggfortify
plot_residual_diagnostics_gg <- function(model) {
  library(ggfortify)
  autoplot(model, which = 1:4, colour = "steelblue", smooth.colour = "red", size = 1) +
    theme_minimal(base_size = 14)
}

# ==== Q3.Cross-validation by month to assess prediction accuracy====
# Ensure monthindex is numeric for CV grouping
demand_data$monthindex_num <- as.numeric(demand_data$monthindex)
demand_data_cleaned_lag$monthindex_num <- as.numeric(demand_data_cleaned_lag$monthindex)
unique_months <- sort(unique(demand_data$monthindex_num))

mod_newM0 <- lm(demand_gross ~ wind + solar_S + temp + wdayindex + monthindex_num, data = demand_data)
mod_newimproved1 <- lm(demand_gross ~ wind + solar_S + temp + wdayindex + monthindex_num + year, data = demand_data)
mod_newimproved2 <- lm(demand_gross ~ wind + solar_S + I(temp^2) + wdayindex + monthindex_num + year, data = demand_data)
mod_newimproved3 <- lm(demand_gross ~ wind + solar_S + I(temp^2) + wdayindex + monthindex_num + year + TE, data = demand_data)
mod_newimproved4 <- lm(demand_gross ~ wind + solar_S + I(temp^2) + wdayindex + monthindex_num + year + TO, data = demand_data)
mod_newimproved5 <- lm(demand_gross ~ lag_demand_1 + lag_demand_2 + lag_demand_3 + wind + solar_S + I(temp^2) + wdayindex + monthindex_num + year + TE, data = demand_data_cleaned_lag)

# Function: compute MSE for a given month as test set (leave-one-month-out CV)
cv_month_mse <- function(holdout_month, formula_model, df) {
  train_data <- df %>% filter(monthindex_num != holdout_month)
  test_data  <- df %>% filter(monthindex_num == holdout_month)
  fit <- lm(formula_model, data = train_data)
  preds <- predict(fit, newdata = test_data)
  mean((test_data$demand_gross - preds)^2, na.rm = TRUE)
}

# Loop over all months, run CV and return monthly MSE vector for a given model
get_monthly_mse <- function(model_form) {
  out <- numeric(length(unique_months))
  for(k in seq_along(unique_months)) {
    holdout <- unique_months[k]
    out[k] <- cv_month_mse(holdout, model_form, demand_data)
  }
  out
}

# Run monthly cross-validation for all models 
mse_M0 <- get_monthly_mse(formula(mod_newM0))
mse_I1 <- get_monthly_mse(formula(mod_newimproved1))
mse_I2 <- get_monthly_mse(formula(mod_newimproved2))
mse_I3 <- get_monthly_mse(formula(mod_newimproved3))
mse_I4 <- get_monthly_mse(formula(mod_newimproved4))
mse_I5 <- get_monthly_mse(formula(mod_newimproved5))

# Combine into a table: MSE for each model and each month
cv_mse_df <- data.frame(
  monthindex_num = unique_months,
  M0         = mse_M0,
  Improved1  = mse_I1,
  Improved2  = mse_I2,
  Improved3  = mse_I3,
  Improved4  = mse_I4,
  Improved5  = mse_I5
)

# Table 1: Cross-validation MSE by month
kbl(cv_mse_df, caption = "<b>Cross-Validation MSE by Month for M0 and Improved Models</b>") %>%
  kable_styling(full_width = FALSE, position = "center", latex_options = "hold_position") %>%
  column_spec(1:6, width = "5cm")


# Table 2: Mean MSE across months (model comparison)
mean_mse_df <- data.frame(
  Model = c("M0", "Improved1", "Improved2", "Improved3", "Improved4", "Improved5"),
  Mean_MSE = c(mean(mse_M0), mean(mse_I1), mean(mse_I2), mean(mse_I3), mean(mse_I4), mean(mse_I5))
)

kbl(mean_mse_df, caption = "<b>Mean MSE across Months</b>") %>%
  kable_styling(full_width = FALSE, position = "center", latex_options = "hold_position") %>%
  column_spec(1:2, width = "10.5cm")

# ==== Peak metrics: peak-day MAPE, underestimation bias, CV RMSE ====

# Helper functions for peak-day metrics
mape <- function(y_true, y_pred) {
  eps <- 1e-6
  mean(abs(y_true - y_pred) / pmax(abs(y_true), eps)) * 100
}
under_bias <- function(y_true, y_pred) {
  mean(pmax(y_true - y_pred, 0))
}
rmse <- function(y_true, y_pred) {
  sqrt(mean((y_true - y_pred)^2))
}

# Collect out-of-sample predictions for each month (leave-one-month-out CV)
unique_months <- sort(unique(demand_data$monthindex_num))
preds_all <- purrr::map_dfr(unique_months, function(holdout) {
  train <- demand_data %>% 
    dplyr::filter(monthindex_num != holdout)
  test  <- demand_data %>% 
    dplyr::filter(monthindex_num == holdout)
  
  tibble::tibble(
    demand_gross = test$demand_gross,
    pred_base    = predict(lm(formula(mod_newM0),        data = train), newdata = test),
    pred_imp     = predict(lm(formula(mod_newimproved5), data = train), newdata = test)
  )
}) %>% 
  dplyr::filter(
    !is.na(demand_gross),
    !is.na(pred_base),
    !is.na(pred_imp)
  )

# Define peak days as top 10% of actual demand
peak_frac      <- 0.10
peak_threshold <- quantile(
  preds_all$demand_gross,
  probs = 1 - peak_frac,
  na.rm = TRUE
)

peak_rows <- preds_all %>% 
  dplyr::filter(demand_gross >= peak_threshold)

# Peak-day metrics
peak_mape_base <- mape(peak_rows$demand_gross, peak_rows$pred_base)
peak_mape_imp  <- mape(peak_rows$demand_gross, peak_rows$pred_imp)

bias_base <- under_bias(peak_rows$demand_gross, peak_rows$pred_base)
bias_imp  <- under_bias(peak_rows$demand_gross, peak_rows$pred_imp)

# Full-sample CV RMSE
rmse_base <- rmse(preds_all$demand_gross, preds_all$pred_base)
rmse_imp  <- rmse(preds_all$demand_gross, preds_all$pred_imp)

# Print summary numbers for the report
cat(sprintf(
  "Peak days: top %.0f%% of demand (threshold ≈ %.0f MW).\n",
  peak_frac * 100, peak_threshold
))

cat(sprintf(
  "Peak-day MAPE: %.2f%% (baseline) → %.2f%% (Improved 5), relative reduction = %.1f%%.\n",
  peak_mape_base,
  peak_mape_imp,
  100 * (peak_mape_base - peak_mape_imp) / peak_mape_base
))

cat(sprintf(
  "Peak underestimation bias: %.1f MW → %.1f MW (%.1f%% reduction).\n",
  bias_base,
  bias_imp,
  100 * (bias_base - bias_imp) / bias_base
))

cat(sprintf(
  "CV RMSE: %.1f MW → %.1f MW (%.1f%% change).\n",
  rmse_base,
  rmse_imp,
  100 * (rmse_imp - rmse_base) / rmse_base
))

# ------------------------ Q4: Model 3 (DSN-based, no lag) ------------------------
# Replaces 2013/14 winter weather variables with those from 1991–2012
simulate_with_DSN_mod3 <- function(base_year = 2013, weather_years = 1991:2012, model = mod_improved3) {
  
  # Extract 2013/14 winter base data (used as structural base)
  base_data <- demand_data %>%
    filter(start_year == base_year, monthindex %in% c(12, 1, 2)) %>%
    mutate(swapped_year = paste0(base_year, "/14"))
  
  # Loop through each historical winter to simulate
  results <- purrr::map_dfr(weather_years, function(w) {
    
    # Extract weather data for a given historical winter (Dec–Feb)
    weather_data <- demand_data %>%
      filter(start_year == w, monthindex %in% c(12, 1, 2)) %>%
      select(DSN, temp, wind, solar_S)
    
    # Replace base year weather with selected historical weather
    sim_data <- base_data %>%
      select(-temp, -wind, -solar_S) %>%
      left_join(weather_data, by = "DSN") %>%
      mutate(
        TE = as.numeric(TE),
        wdayindex = factor(wday(Date) - 1, levels = levels(model$model$wdayindex)),
        monthindex = factor(month(Date), levels = levels(model$model$monthindex)),
        year = factor(2013, levels = levels(model$model$year))
      )
    
    # Make predictions and extract maximum demand
    pred <- predict(model, newdata = sim_data)
    
    data.frame(
      swapped_year = paste0(w, "/", w + 1),
      max_demand = max(pred, na.rm = TRUE)
    )
  })
  
  return(results)
}

results_mod3 <- simulate_with_DSN_mod3()
# Extract observed peak demand for actual 2013/14 winter (ground truth)
observed_peak <- demand_data %>%
  filter(start_year == 2013, monthindex %in% c(12, 1, 2)) %>%
  summarise(max_demand = max(demand_gross, na.rm = TRUE)) %>%
  pull(max_demand)

# ------------------------ Q4: Model 5 (Lag-based) ------------------------

# Simulation function for Model 5 (with lagged features)
# Only replace current weather variables, preserve lagged structure from 2013/14
simulate_max_demand_model5 <- function(data, model) {
  winters <- 1991:2012
  
  purrr::map_dfr(winters, function(w) {
    # Get historical weather (Dec–Feb) for one winter
    weather_data <- demand_data %>%
      filter(start_year == w, monthindex %in% c(12, 1, 2)) %>%
      select(DSN, temp, wind, solar_S)
    
    # Join historical weather to base year data
    sim_data <- data %>%
      filter(start_year == 2013, monthindex %in% c(12, 1, 2)) %>%
      left_join(weather_data, by = "DSN", suffix = c("", ".sim")) %>%
      mutate(
        temp = temp.sim,
        wind = wind.sim,
        solar_S = solar_S.sim
      ) %>%
      select(-ends_with(".sim"))
    
    pred <- predict(model, newdata = sim_data)
    
    data.frame(
      swapped_year = paste0(w, "/", w + 1),
      max_demand = max(pred, na.rm = TRUE)
    )
  })
}

results_mod5 <- simulate_max_demand_model5(demand_data_cleaned_lag, mod_improved5)

# Extract observed peak demand for 2013/14 (ground truth)
observed_peak_mod5 <- demand_data %>%
  filter(start_year == 2013, monthindex %in% c(12, 1, 2)) %>%
  summarise(max_demand = max(demand_gross, na.rm = TRUE)) %>%
  pull(max_demand)