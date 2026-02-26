# ============================================================================
# ARFIMA Analysis for Air Quality Forecasting
# Author: Ivan Fung
# Year: 2018
# Project: FSP Concentration Forecasting using Long-Memory Time Series Models
# Institution: CUHK Institute of Future Cities
# ============================================================================

# ============================================================================
# 1. SETUP AND DATA LOADING
# ============================================================================

library(ggplot2)
library(forecast)
library(tseries)
library(MFDFA)
library(fracdiff)
library(tidyr)
library(dplyr)
library(gridExtra)
library(arfima)

load('~/trimmed.RData')

target <- unlist(pollutants.list$FSP)

# ============================================================================
# 2. STATIONARITY TESTING
# ============================================================================

# Augmented Dickey-Fuller test for unit root
adf.test(target)

# Apply first differencing to achieve stationarity
target <- diff(target)

# ============================================================================
# 3. TRAIN/TEST SPLIT
# ============================================================================

test_prop <- 0.05
train <- head(target, length(target)-round(length(target)*test_prop))
test <- tail(target,round(length(target)*test_prop))

# ============================================================================
# 4. LONG-MEMORY PARAMETER ESTIMATION (MFDFA)
# ============================================================================

m <- 2
q <- 2
scale <- m+3 : round(length(train)/4)
temp <- MFDFA(train,scale = scale, m=m, q=q)
(d <- temp$Hq - 0.5)

# ============================================================================
# 5. MODEL IDENTIFICATION (ACF/PACF)
# ============================================================================

Acf(diffseries(train,d),main ='ACF of X_d')
Pacf(diffseries(train,d), main = 'PACF of X_d')
p <- 7
q <- 3 #max q is adjusted to 3

# ============================================================================
# 6. MODEL 1: ARFIMA(p,d,q) - Full ARMA Structure
# ============================================================================

order<-arimaorder(auto.arima(diffseries(train,d),max.p = p,max.q = q,max.d=0,max.P = 0,max.Q = 0,max.D = 0,method = "ML",ic="aic",stepwise = F))
arimaorder(auto.arima(diffseries(train,d),max.p = p,max.q = q,max.d=0,max.P = 0,max.Q = 0,max.D = 0))
p <- order[1]
q <- order[3]

mod <- arfima(train,order = c(p,0,q),fixed = list(frac=d,phi=NA,theta=NA))
parm <- coef(mod)
(phi <- parm[1:p])
(theta <- parm[p+1:q])

pred <- arfima(test,order = c(p,0,q), fixed = list(phi=phi, frac = d, theta = theta))

res <- resid(pred)

arma_RMSE <- unlist(lapply(res, function(x) sqrt(mean(x^2))))
arma_MAPE <- mean(abs(unlist(res)/diffseries(test,d)))*100
arma_MAE <- mean(abs(unlist(res)))

# ============================================================================
# 7. MODEL 2: ARFIMA(p,d,0) - Autoregressive Only
# ============================================================================

p <- 7
q <- 3 #max q is adjusted to 3
order<-arimaorder(auto.arima(diffseries(train,d),max.p = p,max.q = 0,max.d=0,max.P = 0,max.Q = 0,max.D = 0,method = "ML",ic="aic",stepwise = F))
p <- order[1]
q <- order[3]

mod <- arfima(train,order = c(p,0,q),fixed = list(frac=d,phi=NA,theta=NA))
parm <- coef(mod)
(phi <- parm[1:p])

pred <- arfima(test,order = c(p,0,q), fixed = list(phi=phi, frac = d, theta = NA))
res <- resid(pred)
ar_RMSE <- unlist(lapply(res, function(x) sqrt(mean(x^2))))
ar_MAPE <- mean(abs(unlist(res)/diffseries(test,d)))*100
ar_MAE <- mean(abs(unlist(res)))

# ============================================================================
# 8. MODEL 3: ARFIMA(0,d,q) - Moving Average Only
# ============================================================================

p <- 7
q <- 3 #max q is adjusted to 3
(order<-arimaorder(auto.arima(diffseries(train,d),max.p = 0,max.q = q,max.d=0,max.P = 0,max.Q = 0,max.D = 0,method = "ML",ic="aic",stepwise = F)))
arimaorder(auto.arima(diffseries(train,d),max.p = 0,max.q = q,max.d=0,max.P = 0,max.Q = 0,max.D = 0))
p <- order[1]
q <- order[3]

mod <- arfima(train,order = c(p,0,q),fixed = list(frac=d,phi=NA,theta=NA))
parm <- coef(mod)
(theta <- parm[p+1:q])

pred <- arfima(test,order = c(p,0,q), fixed = list(phi=NA, frac = d, theta = theta))
res <- resid(pred)
ma_RMSE <- unlist(lapply(res, function(x) sqrt(mean(x^2))))
ma_MAPE <- mean(abs(unlist(res)/diffseries(test,d)))*100
ma_MAE <- mean(abs(unlist(res)))

# ============================================================================
# 9. MODEL EVALUATION
# ============================================================================

#RMSE
arma_RMSE
ar_RMSE
ma_RMSE
#MAPE
arma_MAPE
ar_MAPE
ma_MAPE
#MAE
arma_MAE
ar_MAE
ma_MAE

# ============================================================================
# 10. VISUALIZATION - BEST MODEL (ARFIMA(0,d,q))
# ============================================================================

# Re-fit best model for visualization
p <- 7
q <- 3 #max q is adjusted to 3
(order<-arimaorder(auto.arima(diffseries(train,d),max.p = 0,max.q = q,max.d=0,max.P = 0,max.Q = 0,max.D = 0,method = "ML",ic="aic",stepwise = F)))
arimaorder(auto.arima(diffseries(train,d),max.p = 0,max.q = q,max.d=0,max.P = 0,max.Q = 0,max.D = 0))
p <- order[1]
q <- order[3]

mod <- arfima(train,order = c(p,0,q),fixed = list(frac=d,phi=NA,theta=NA))
parm <- coef(mod)
(theta <- parm[p+1:q])

pred <- arfima(test,order = c(p,0,q), fixed = list(phi=NA, frac = d, theta = theta))
res <- resid(pred)

# Prepare data for visualization
t <- tail(datevector,round(length(target)*0.05))
onestep <- unlist(fitted(pred))
actual <- diffseries(test,d)
actual <- test

df <- data.frame(t,test, onestep)
names(df) <- c("Date", "Actual", "Prediction")

df <- df %>% gather(key = "variable", value = "value", -Date)

# Generate forecast plot
ggplot(df, aes(x = Date, y = value)) + 
  geom_line(aes(color = variable),size = 1) +
  geom_point(aes(shape= variable, color=variable)) + 
  scale_shape_manual(values = c(4,1)) + 
  scale_color_manual(values = c("#00AFBB", "#FC4E07")) + 
  labs(title = paste("ARFIMA(0,",d,",",q,") - Actual and Prediction - FSP",sep=""))

# ============================================================================
# END OF ANALYSIS
# ============================================================================

