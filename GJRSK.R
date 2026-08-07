## GARCHSK model
library(GARCHSK)
setwd("C:/Users/ChenZixu/Desktop/SSCI/Method")   
getwd()
returns_data = read.csv('All_data_return.csv')
asset_names = names(returns_data)[2:8]
volatility_data = data.frame(DATE = returns_data$DATE)
skewness_data   = data.frame(DATE = returns_data$DATE)
kurtosis_data   = data.frame(DATE = returns_data$DATE)
for (asset in asset_names) {
  gjr_model = gjrsk_est(returns_data[[asset]])               
  model_output = gjrsk_construct(gjr_model$params, returns_data[[asset]])  
  
  volatility_data[[asset]] = model_output$h
  skewness_data[[asset]]   = model_output$sk
  kurtosis_data[[asset]]   = model_output$ku
}
num_assets = length(asset_names)
num_parameters = 13
param_and_pval_matrix = matrix(0, 2 * num_assets, num_parameters)
for (i in seq_along(asset_names)) {
  asset = asset_names[i]
  gjr_model = gjrsk_est(returns_data[[asset]])
  model_params = gjr_model$params
  t_stats = gjr_model$tstats
  p_values = 2 * pt(-abs(t_stats), df = nrow(returns_data) - 1)
  
  row_index = 2 * i - 1
  param_and_pval_matrix[row_index, ]     = model_params
  param_and_pval_matrix[row_index + 1, ] = p_values
}
write.csv(param_and_pval_matrix, 'GJRSK_results.csv', row.names = FALSE)
write.csv(volatility_data, 'Volatility.csv', row.names = FALSE)
write.csv(skewness_data,   'Skewness.csv', row.names = FALSE)
write.csv(kurtosis_data,   'Kurtosis.csv', row.names = FALSE)

## Descriptive statistic
library(e1071)     
library(tseries)   
library(FinTS)     
returns_data = read.csv('All_data_return.csv')
numeric_data = returns_data[, 2:ncol(returns_data)]  
num_stats = 15
num_assets = ncol(numeric_data)
descriptive_matrix = matrix(0, nrow = num_stats, ncol = num_assets)
colnames(descriptive_matrix) = names(numeric_data)
rownames(descriptive_matrix) = c(
  "Min", "1st Qu.", "Median", "Mean", "3rd Qu.", "Max",
  "Skewness", "Kurtosis", "Std. Deviation",
  "Jarque-Bera Statistic", "Jarque-Bera p-value",
  "ADF Statistic", "ADF p-value",
  "ARCH(10) Statistic", "ARCH(10) p-value"
)
for (i in 1:num_assets) {
  asset_series = numeric_data[, i]
  
  desc_summary = summary(asset_series)
  descriptive_matrix[1:6, i]  = as.numeric(desc_summary)  # Min, 1Q, Median, Mean, 3Q, Max
  
  descriptive_matrix[7, i]  = skewness(asset_series)
  descriptive_matrix[8, i]  = kurtosis(asset_series)
  descriptive_matrix[9, i]  = sd(asset_series)
  
  jb_test = jarque.bera.test(asset_series)
  descriptive_matrix[10, i] = jb_test$statistic
  descriptive_matrix[11, i] = jb_test$p.value
  
  adf_test = adf.test(asset_series)
  descriptive_matrix[12, i] = adf_test$statistic
  descriptive_matrix[13, i] = adf_test$p.value
  
  arch_test = ArchTest(asset_series, lags = 10)
  descriptive_matrix[14, i] = arch_test$statistic
  descriptive_matrix[15, i] = arch_test$p.value
}
write.csv(round(descriptive_matrix, 3), file = "Descriptive statistic.csv")
