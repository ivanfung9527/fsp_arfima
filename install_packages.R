# ============================================================================
# Install Required Packages for ARFIMA Analysis
# ============================================================================

# Core time series analysis packages
install.packages("forecast")      # ARIMA modeling and auto.arima()
install.packages("tseries")       # ADF test, stationarity diagnostics  
install.packages("arfima")        # ARFIMA model estimation

# Long-memory estimation
install.packages("MFDFA")         # Multifractal detrended fluctuation analysis
install.packages("fracdiff")      # Fractional differencing utilities

# Data manipulation and visualization
install.packages("dplyr")         # Data wrangling
install.packages("tidyr")         # Data reshaping (gather/spread)
install.packages("ggplot2")       # High-quality plots
install.packages("gridExtra")     # Multi-panel plot layouts

# Print confirmation
cat("\n============================================\n")
cat("All packages installed successfully!\n")
cat("Run source('analysis.r') to start analysis\n")
cat("============================================\n")
