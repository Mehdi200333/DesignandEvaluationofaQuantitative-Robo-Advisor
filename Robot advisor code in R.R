library("quantmod")
library("PerformanceAnalytics")
library("rugarch")
library("quadprog")
library("PortfolioAnalytics")
library("xts")

#-------------------------------------------------------------------------------
#Acquisition of the 5 ETFs

tickers <- c("IVV","EEM","AGG","IXC","IXN")


date.start <- as.Date("2007-01-01")
date.end   <- as.Date("2026-04-01")

daily.close <- c()

for (ticker in tickers){
  
  cat(ticker,"\n")
  
  price <- suppressWarnings(
    getSymbols(Symbols = ticker,
               src = "yahoo",
               from = date.start,
               to = date.end,
               auto.assign = FALSE)
    )
  
  adjusted.price <- price[,6]
  daily.close <- cbind(daily.close, adjusted.price)
}


colnames(daily.close) <- tickers

plot(daily.close, legend.loc = "topleft")

plot(
  sweep(monthly.close, MARGIN = 2, FUN = "/", STATS = as.numeric(monthly.close[1,])),
  legend.loc = "topleft",
  main = "Normalized ETF Prices"
)
#-------------------------------------------------------------------------------
#Daily returns + annualized volatility 

returns.daily <- CalculateReturns(daily.close)

returns.daily <- returns.daily[-1,]

summary(returns.daily)

plot(returns.daily[,1]["2026-01-01/2026-03-01"])
plot(returns.daily[,2]["2026-01-01/2026-03-01"])
plot(returns.daily)

#index 1 is for IVV -> iShares Core S&P 500 ETF
#index 2 is for EEM -> iShares MSCI Emerging Markets ETF
#index 3 is for AGG -> iShares Core U.S. Aggregate Bond ETF
#index 4 is for IXC -> iShares Global Energy ETF
#index 5 is for IXN -> iShares Global Technology ETF

annual.vol <- apply(returns.daily,2,sd)*sqrt(252)
annual.vol

annualized_return <- apply(returns.daily, 2, function(x) {
  prod(1 + x)^(252 / length(x)) - 1
})
annualized_return

metrics <- data.frame(
  ETF = colnames(returns.daily),
  Annualized_Return = annualized_return,
  Annualized_Volatility = annual.vol
)
# Sharpe ratio (ris free rate rf = 0)
metrics$Sharpe <- metrics$Annualized_Return / metrics$Annualized_Volatility
metrics

#-------------------------------------------------------------------------------
# GARCH model grid


model_grid <- data.frame(
  variance.model = c(
    "sGARCH","sGARCH","sGARCH",
    "gjrGARCH","gjrGARCH","gjrGARCH"
  ),
  distribution.model = c(
    "norm","std","sstd",
    "norm","std","sstd"
  ),
  arma_p = c(
    0,0,0,
    0,0,0
  ),
  arma_q = c(
    0,0,0,
    0,0,0
  ),
  stringsAsFactors = FALSE
)

model_grid$model_name <- paste0(
  model_grid$variance.model, "_",
  model_grid$distribution.model, "_ARMA(",
  model_grid$arma_p, ",", model_grid$arma_q, ")"
)

model_grid

#-------------------------------------------------------------------------------
# Function to build a GARCH specification

make_garch_spec <- function(var_model, dist_model, arma_p = 0, arma_q = 0) {
  spec <- ugarchspec(
    mean.model = list(armaOrder = c(arma_p, arma_q),include.mean = TRUE),
    variance.model = list(model = var_model,garchOrder = c(1, 1)),
    distribution.model = dist_model)
  
  return(spec)
}

#TEST1
spec_test <- make_garch_spec(
  var_model  = model_grid$variance.model[1],
  dist_model = model_grid$distribution.model[1],
  arma_p     = model_grid$arma_p[1],
  arma_q     = model_grid$arma_q[1]
)

ret_ixn <- returns.daily[, "IXN"]

fit_test <- ugarchfit(
  spec = spec_test,
  data = ret_ixn,
  solver = "hybrid"
)
coef(fit_test)


#-------------------------------------------------------------------------------
# Coverage / VaR validation functions 

HitSequence <- function (returns_X, VaR_X) 
{
  N = length(returns_X)
  Hit_X = numeric(N)
  Hit_X[which(returns_X <= VaR_X)] = 1L
  return(Hit_X)
} #return a vector of 0 (no exceedence) or 1 (there is an exceedence in that day)

Kupiec <- function (Hit, tau) 
{
  N = length(Hit)
  x = sum(Hit)
  rate = x/N
  test = -2 * log(((1 - tau)^(N - x) * tau^x)/((1 - rate)^(N - 
                                                             x) * rate^x))
  if (is.nan(test)) 
    test = -2 * ((N - x) * log(1 - tau) + x * log(tau) - 
                   (N - x) * log(1 - rate) - x * log(rate))
  pvalue = 1 - pchisq(test, df = 1)
  LRpof = c(test, pvalue)
  names(LRpof) = c("Test", "Pvalue")
  return(LRpof)
}# returns the test and the Pvalue of Kupiec 

BacktestVaR <- function (data, VaR, alpha, Lags = 4L) 
{
  vY = data
  vVaR = VaR
  dTau = alpha
  vY = as.numeric(vY)
  vVaR = as.numeric(vVaR)
  Hit = HitSequence(vY, vVaR)
  LRuc = Kupiec(Hit, dTau)
  LRcc = Christoffersen(Hit, dTau)
  lOut = list(LRuc = LRuc, LRcc = LRcc)
  return(lOut)
}

Christoffersen <- function (Hit, tau) 
{
  n00 = n01 = n10 = n11 = 0
  N = length(Hit)
  for (i in 2:N) {
    if (Hit[i] == 0L & Hit[i - 1L] == 0L) 
      n00 = n00 + 1
    if (Hit[i] == 0L & Hit[i - 1L] == 1L) 
      n01 = n01 + 1
    if (Hit[i] == 1L & Hit[i - 1L] == 0L) 
      n10 = n10 + 1
    if (Hit[i] == 1L & Hit[i - 1L] == 1L) 
      n11 = n11 + 1
  }
  pi0 = n01/(n00 + n01)
  pi1 = n11/(n10 + n11)
  pi = (n01 + n11)/(n00 + n01 + n10 + n11)
  LRind = -2 * log(((1 - pi)^(n00 + n10) * pi^(n01 + n11))/((1 - 
                                                               pi0)^n00 * pi0^n01 * (1 - pi1)^n10 * pi1^n11))
  if (is.nan(LRind)) 
    LRind = -2 * ((n00 + n10) * log(1 - pi) + (n01 + n11) * 
                    log(pi) - n00 * log(1 - pi0) - n01 * log(pi0) - n10 * 
                    log(1 - pi1) - n11 * log(pi1))
  LRpof = Kupiec(Hit, tau)["Test"]
  LRcc = LRpof + LRind
  pvalue = 1 - pchisq(LRcc, df = 2L)
  LRcc = c(LRcc, pvalue)
  names(LRcc) = c("Test", "Pvalue")
  return(LRcc)
}# returns the test and the Pvalue of the combinaison between Kupiec and Christoffersen



#-------------------------------------------------------------------------------
# Rolling GARCH estimation
run_garch_roll <- function(ret_series, spec,
                           n_start = 1260,
                           refit_every = 21,
                           alpha = 0.05) { # We estimate on 60 months and predict for one month
  
  ret_series <- na.omit(ret_series)
  
  roll <- ugarchroll(
    spec = spec,
    data = ret_series,
    n.start = n_start,
    refit.window = "moving",
    window.size = n_start,
    refit.every = refit_every,
    calculate.VaR = TRUE,
    VaR.alpha = alpha
  )
  
  return(roll)
}


#TEST2

spec_test <- make_garch_spec(
  var_model  = model_grid$variance.model[1],
  dist_model = model_grid$distribution.model[1],
  arma_p     = model_grid$arma_p[1],
  arma_q     = model_grid$arma_q[1]
)
garchroll_test <- run_garch_roll(returns.daily[,1],spec_test,n_start = 1260,
               refit_every = 21,
               alpha = 0.05)

df_roll <- as.data.frame(garchroll_test)
head(df_roll)
colnames(df_roll)
realized <- df_roll$Realized
Var_test <- quantile(garchroll_test,probs=0.05)
Var_test


length(realized)
length(Var_test)

#-------------------------------------------------------------------------------
# Evaluate one model on one ETF

evaluate_one_model <- function(ret_series, model_row,
                               n_start = 1260,
                               refit_every = 21,
                               alpha = 0.05) {
  
  spec <- make_garch_spec(
    var_model = model_row$variance.model,
    dist_model = model_row$distribution.model,
    arma_p = model_row$arma_p,
    arma_q = model_row$arma_q
  )
  
  out <- tryCatch({
    
    roll_obj <- run_garch_roll(
      ret_series = ret_series,
      spec = spec,
      n_start = n_start,
      refit_every = refit_every,
      alpha = alpha
    )
    
    df_roll <- as.data.frame(roll_obj)
    realized <- df_roll$Realized
    VaR <- quantile(roll_obj, probs = alpha)
    
    coverage <- mean(realized <= VaR)
    
    bt <- BacktestVaR(
      data = realized,
      VaR = VaR,
      alpha = alpha
    )
    
    data.frame(
      model_name = model_row$model_name,
      variance.model = model_row$variance.model,
      distribution.model = model_row$distribution.model,
      arma_p = model_row$arma_p,
      arma_q = model_row$arma_q,
      coverage = coverage,
      kupiec_pvalue = as.numeric(bt$LRuc["Pvalue"]),
      christoffersen_pvalue = as.numeric(bt$LRcc["Pvalue"]),
      stringsAsFactors = FALSE
    )
    
  }, error = function(e) {
    
    data.frame(
      model_name = model_row$model_name,
      variance.model = model_row$variance.model,
      distribution.model = model_row$distribution.model,
      arma_p = model_row$arma_p,
      arma_q = model_row$arma_q,
      coverage = NA,
      kupiec_pvalue = NA,
      christoffersen_pvalue = NA,
      stringsAsFactors = FALSE
    )
  })
  
  return(out)
}

#-------------------------------------------------------------------------------
# Evaluate all candidate models for one ETF

evaluate_models_for_etf <- function(ret_series, model_grid, etf_name,
                                    n_start = 1260,
                                    refit_every = 21,
                                    alpha = 0.05) {
  
  results_list <- vector("list", nrow(model_grid))
  
  for (k in 1:nrow(model_grid)) {
    
    cat("ETF:", etf_name, "| Model:", model_grid$model_name[k], "\n")
    
    results_list[[k]] <- evaluate_one_model(
      ret_series = ret_series,
      model_row = model_grid[k, ],
      n_start = n_start,
      refit_every = refit_every,
      alpha = alpha
    )
  }
  
  results_df <- do.call(rbind, results_list)
  results_df$ETF <- etf_name
  results_df$coverage_distance <- abs(results_df$coverage - alpha)
  
  results_df <- results_df[, c(
    "ETF","model_name","variance.model","distribution.model",
    "arma_p","arma_q","coverage","coverage_distance",
    "kupiec_pvalue","christoffersen_pvalue"
  )]
  
  return(results_df)
}

#TEST2
results_ixn <- evaluate_models_for_etf(
  ret_series = returns.daily[, "IXN"],
  model_grid = model_grid,
  etf_name = "IXN",
  n_start = 1260,
  refit_every = 21,
  alpha = 0.05
)

results_ixn[order(results_ixn$coverage_distance), ]



#-------------------------------------------------------------------------------
# Evaluation of ALL 5 ETFS (6 models per ETF and choice of the best model per ETF)

results_all <- list()

for (ticker in tickers) {
  
  cat("Running models for", ticker, "\n")
  
  results_all[[ticker]] <- evaluate_models_for_etf(
    ret_series = returns.daily[, ticker],
    model_grid = model_grid,
    etf_name = ticker,
    n_start = 1260,
    refit_every = 21,
    alpha = 0.05
  )
}

for (i in 1:5) {
  print(results_all[i])
}

#-------------------------------------------------------------------------------
#-------------------------------------------------------------------------------

tickers <- c("IVV", "EEM", "AGG", "IXC", "IXN")

date.start <- as.Date("2007-01-01")
date.end   <- as.Date("2026-04-01")

monthly.close <- c()

for (ticker in tickers) {
  
  cat(ticker, "\n")
  
  price <- suppressWarnings(
    getSymbols(Symbols = ticker,
               src = "yahoo",
               from = date.start,
               to = date.end,
               auto.assign = FALSE)
  )
  
  adjusted.price <- price[ ,6]
  monthly.close  <- cbind(monthly.close, to.monthly(adjusted.price)[,4])
}

colnames(monthly.close) <- tickers

#Monthly adjusted prices
plot(monthly.close,  legend.loc = "topleft")

#Standardized prices to compare evolution
plot(
  sweep(monthly.close, MARGIN = 2, FUN = "/", STATS = as.numeric(monthly.close[1,])),
  legend.loc = "topleft",main = "Normalized ETF monthly Prices"
)

#Returns/Mean/Standard deviation

returns <- CalculateReturns(monthly.close)
returns <- returns[-1,]
returns
summary(returns)

vMu <- colMeans(returns)
vMu
mCov <- cov(returns)
vSd <- sqrt(diag(mCov))
vSd

# Scatter plot mean-volatility
plot(vSd, vMu, col = "gray",
     xlab = "Standard deviation (monthly)",
     ylab = "Average return (monthly)",
     xlim = c(0, max(vSd) + 0.01),
     ylim = c(min(vMu) - 0.002, max(vMu) + 0.002),
     las = 1)
text(vSd, vMu, labels = colnames(returns), cex = 0.7)


# Efficient frontier with 0 <= w <= 1

N <- ncol(mCov)
target.mu.grid <- seq(min(vMu), max(vMu), length.out = 100)

# Weight matrix to store all optimized weights
weight.matrix <- matrix(NA, nrow = length(target.mu.grid), ncol = N)

# Constraints
l <- rep(0, N)
u <- rep(1, N)
At <- rbind(rep(1, N), vMu, diag(rep(1, N)), diag(rep(-1, N)))
Amat <- t(At)

dvec <- rep(0, N)

for(i in 1:length(target.mu.grid)){
  bound <- c(1, target.mu.grid[i], l, -u)
  out <-  try(solve.QP( Dmat = mCov, dvec = dvec, 
                        Amat= Amat, bvec=bound,meq=2)$solution ,silent=TRUE)
  if(class(out) != "try-error"){
    weight.matrix[i,] <- out
  }
}

# remove the NAs
weight.matrix <- na.omit(weight.matrix)

# Mean and SD values of the portfolio with optimized and efficient weights
sd.optimal <- apply(weight.matrix, 1, FUN = function(w) sqrt(t(w) %*% mCov %*% w))
mu.optimal <- apply(weight.matrix, 1, FUN = function(w) t(w) %*% vMu)

n1=which.min(sd.optimal)
idx <- mu.optimal >= mu.optimal[n1]


lines(sd.optimal[idx], mu.optimal[idx], col = "green", lwd = 2)




# -------------------------------------------------------------------------
# Efficient frontier with 0 <= w <= 0.35

weight.matrix2 <- matrix(NA, nrow = length(target.mu.grid), ncol = N)

u <- rep(0.35, N)

for(i in 1:length(target.mu.grid)){
  
  bound <- c(1, target.mu.grid[i], l, -u)
  
  out <- try(
    solve.QP(Dmat = mCov, dvec = dvec,
             Amat = Amat, bvec = bound, meq = 2)$solution,
    silent = TRUE
  )
  
  if(class(out) != "try-error"){
    weight.matrix2[i,] <- out
  }
}

weight.matrix2 <- na.omit(weight.matrix2)

sd.optimal2 <- apply(weight.matrix2, 1, FUN = function(w) sqrt(t(w) %*% mCov %*% w))
mu.optimal2 <- apply(weight.matrix2, 1, FUN = function(w) t(w) %*% vMu)

n2=which.min(sd.optimal2)
idx <- mu.optimal2 >= mu.optimal2[n2]

lines(sd.optimal2[idx], mu.optimal2[idx], col = "blue", lwd = 2)



# -------------------------------------------------------------------------
# Minimum variance and maximum Sharpe ratio portfolios
# under full investment,long only, max 35% weights

w.min.var <- weight.matrix2[n2,]
w.max.sharpe <- weight.matrix2[which.max(mu.optimal2 / sd.optimal2), ]

w.min.var
w.max.sharpe

names(w.min.var) <- tickers
names(w.max.sharpe) <- tickers

# Table of weights
weights.table <- data.frame(
  ETF = tickers,
  MinVariance = round(w.min.var, 4),
  MaxSharpe = round(w.max.sharpe, 4)
)

weights.table

# A little Check that weights sum to one
sum(w.min.var)
sum(w.max.sharpe)

# Portfolio statistics
#min variance
mu.min.var <- sum(w.min.var * vMu)
sd.min.var <- sqrt(t(w.min.var) %*% mCov %*% w.min.var)
sharpe.min.var <- mu.min.var / sd.min.var


#max_sharp ratio
mu.max.sharpe <- sum(w.max.sharpe * vMu)
sd.max.sharpe <- sqrt(t(w.max.sharpe) %*% mCov %*% w.max.sharpe)
sharpe.max.sharpe <- mu.max.sharpe / sd.max.sharpe

portfolio.summary <- data.frame(
  Portfolio = c("Minimum Variance", "Maximum Sharpe"),
  MeanReturn = round(c(mu.min.var, mu.max.sharpe), 4),
  Volatility = round(c(sd.min.var, sd.max.sharpe), 4),
  SharpeRatio = round(c(sharpe.min.var, sharpe.max.sharpe), 4)
)

portfolio.summary

# -------------------------------------------------------------------------
# Portfolio returns
returns.min.var <- Return.portfolio(R = returns, weights = w.min.var, rebalance_on = "months")
returns.max.sharpe <- Return.portfolio(R = returns, weights = w.max.sharpe, rebalance_on = "months")

# Merge all returns into a single xts object
preturns <- merge(returns.min.var, returns.max.sharpe)

# Set the column names
colnames(preturns) <- c("Minimum Variance", "Maximum Sharpe ratio")

# Evaluating the performance in terms of mean, sd and Sharpe ratio
preturns_trunc <- preturns["2012-02/"]
table.AnnualizedReturns(preturns_trunc)

# Plot the cumulative performance
chart.CumReturns(preturns, wealth.index = TRUE, legend.loc = "topleft", main = "In-sample cumulative performance")

# -------------------------------------------------------------------------
# -------------------------------------------------------------------------


# Out-of-sample backtest
# -------------------------------------------------------------------------

# define length of the rolling estimation window
estim.length <- 60 # number of months in the estimation sample
tmp <- vector(mode = "numeric", length = nrow(returns) - estim.length)
oos.perf.min.var <- oos.perf.eq <- oos.perf.max.sharpe <- tmp
n.obs <- nrow(returns)

# loop over the portfolio investment period
for (j in 1:(n.obs - estim.length)) {
  
  cat("Backtest ", j, "\n")
  
  # estimation data
  estim.ret <- returns[j:(j + estim.length - 1), ]
  
  # test data: next month return
  oos.ret <- returns[(j + estim.length), ]
  
  # Estimate mean and covariance matrix on the estimation data
  vMu <- colMeans(estim.ret)
  mCov <- cov(estim.ret)
  
  # Cardinality
  N <- ncol(mCov)
  
  # define the grid of target return
  target.mu.grid <- seq(min(vMu), max(vMu), length.out = 100)
  
  # define the weight matrix to store all optimized weights
  weight.matrix <- matrix(NA, nrow = length(target.mu.grid), ncol = N)
  
  # define the constraints
  l <- rep(0, N)
  u <- rep(0.35, N)
  At <- rbind(rep(1, N), vMu, diag(rep(1, N)), diag(rep(-1, N)))
  Amat <- t(At)
  
  # define the objective function
  dvec <- rep(0, N)
  
  # run the loop over target returns
  for (i in 1:length(target.mu.grid)) {
    
    bound <- c(1, target.mu.grid[i], l, -u)
    
    out <- try(
      solve.QP(Dmat = mCov, dvec = dvec,
               Amat = Amat, bvec = bound, meq = 2)$solution,
      silent = TRUE
    )
    
    if (class(out) != "try-error") {
      weight.matrix[i, ] <- out
    }
  }
  
  # remove the NAs
  weight.matrix <- na.omit(weight.matrix)
  
  # compute the estimated mean and sd values of optimized weights
  sd.optimal <- apply(weight.matrix, 1, FUN = function(w) sqrt(t(w) %*% mCov %*% w))
  mu.optimal <- apply(weight.matrix, 1, FUN = function(w) t(w) %*% vMu)
  n=which.min(sd.optimal)
  
  # extract the weights
  weight.min.var <- weight.matrix[n, ]
  weight.max.sharpe <- weight.matrix[which.max(mu.optimal / sd.optimal), ]
  
  # equal weight portfolio
  weight.eq <- rep(1 / N, N)
  
  # out-of-sample performance at month j + estim.length
  oos.perf.min.var[j] <- sum(oos.ret * weight.min.var)
  oos.perf.max.sharpe[j] <- sum(oos.ret * weight.max.sharpe)
  oos.perf.eq[j] <- sum(oos.ret * weight.eq)
}

# Out-of-sample returns series
# -------------------------------------------------------------------------

oos.ret <- cbind(oos.perf.min.var, oos.perf.eq, oos.perf.max.sharpe)
oos.ret <- xts(oos.ret, order.by = index(returns)[(estim.length + 1):nrow(returns)])

colnames(oos.ret) <- c("Minimum Variance", "Equally Weighted", "Maximum Sharpe ratio")

table.AnnualizedReturns(oos.ret)

chart.CumReturns(oos.ret, wealth.index = TRUE, legend.loc = "topleft", main = "Out-of-sample cumulative performance")


# Out-of-sample backtest using the GARCH Models chosen for each ETF
# -------------------------------------------------------------------------
oos.ret.static <- oos.ret
# -------------------------------------------------------------------------
# Selected GARCH models (chosen manually from the rolling VaR results)
# -------------------------------------------------------------------------

selected_models <- data.frame(
  ETF = c("IVV", "EEM", "AGG", "IXC", "IXN"),
  variance.model = c("gjrGARCH", "gjrGARCH", "gjrGARCH", "gjrGARCH", "gjrGARCH"),
  distribution.model = c("sstd", "norm", "sstd", "sstd", "sstd"),
  arma_p = c(0, 0, 0, 0, 0),
  arma_q = c(0, 0, 0, 0, 0),
  stringsAsFactors = FALSE
)

# Out-of-sample backtest with GARCH covariance
# -------------------------------------------------------------------------

estim.length <- 60 # number of months in the estimation sample
tmp <- vector(mode = "numeric", length = nrow(returns) - estim.length)
oos.perf.min.var.garch <- oos.perf.eq.garch <- oos.perf.max.sharpe.garch <- tmp
n.obs <- nrow(returns)

# loop over the portfolio investment period
for (j in 1:(n.obs - estim.length)) {
  
  cat("GARCH Backtest ", j, "\n")
  
  # estimation data (monthly)
  estim.ret <- returns[j:(j + estim.length - 1), ]
  
  # test data: next month return
  oos.ret.next <- returns[(j + estim.length), ]
  
  # Estimate expected returns on the monthly estimation data
  vMu <- colMeans(estim.ret)
  
  # Corresponding daily data over the same 60-month window
  start.month <- format(index(estim.ret)[1], "%Y-%m")
  end.month   <- format(index(estim.ret)[nrow(estim.ret)], "%Y-%m")
  estim.ret.daily <- returns.daily[paste0(start.month, "/", end.month), tickers]
  
  # -----------------------------------------------------------------------
  # Build the GARCH-based covariance matrix
  # -----------------------------------------------------------------------
  
  sigma.monthly <- rep(NA, length(tickers))
  names(sigma.monthly) <- tickers
  
  for (k in 1:length(tickers)) {
    
    model.row <- selected_models[selected_models$ETF == tickers[k], ]
    
    spec <- make_garch_spec(
      var_model = model.row$variance.model,
      dist_model = model.row$distribution.model,
      arma_p = 0,
      arma_q = 0
    )
    
    fit <- try(
      ugarchfit(
        spec = spec,
        data = na.omit(estim.ret.daily[, k]),
        solver = "hybrid"
      ),
      silent = TRUE
    )
    
    if (class(fit) != "try-error") {
      
      forecast <- ugarchforecast(fit, n.ahead = 1)
      sigma.daily <- as.numeric(sigma(forecast))[1]
      
      # convert daily volatility into monthly volatility
      sigma.monthly[k] <- sigma.daily * sqrt(21)
    }
  }
  
  # correlation matrix from observed daily returns over the same period
  R <- cor(estim.ret.daily, use = "pairwise.complete.obs")
  
  # if one GARCH estimation failed, fallback to static covariance
  if (sum(is.na(sigma.monthly)) > 0) {
    mCov <- cov(estim.ret)
  } else {
    D <- diag(sigma.monthly)
    mCov <- D %*% R %*% D
  }
  
  # Portfolio optimization (same code as before)
  # -----------------------------------------------------------------------
  
  # Cardinality
  N <- ncol(mCov)
  
  # define the grid of target return
  target.mu.grid <- seq(min(vMu), max(vMu), length.out = 100)
  
  # define the weight matrix to store all optimized weights
  weight.matrix <- matrix(NA, nrow = length(target.mu.grid), ncol = N)
  
  # define the constraints
  l <- rep(0, N)
  u <- rep(0.35, N)
  At <- rbind(rep(1, N), vMu, diag(rep(1, N)), diag(rep(-1, N)))
  Amat <- t(At)
  
  # define the objective function
  dvec <- rep(0, N)
  
  # run the loop over target returns
  for (i in 1:length(target.mu.grid)) {
    
    bound <- c(1, target.mu.grid[i], l, -u)
    
    out <- try(
      solve.QP(Dmat = mCov, dvec = dvec,
               Amat = Amat, bvec = bound, meq = 2)$solution,
      silent = TRUE
    )
    
    if (class(out) != "try-error") {
      weight.matrix[i, ] <- out
    }
  }
  
  # remove the NAs
  weight.matrix <- na.omit(weight.matrix)
  
  # compute the estimated mean and sd values of optimized weights
  sd.optimal <- apply(weight.matrix, 1, FUN = function(w) sqrt(t(w) %*% mCov %*% w))
  mu.optimal <- apply(weight.matrix, 1, FUN = function(w) t(w) %*% vMu)
  n <- which.min(sd.optimal)
  
  # extract the weights
  weight.min.var <- weight.matrix[n, ]
  weight.max.sharpe <- weight.matrix[which.max(mu.optimal / sd.optimal), ]
  
  # equal weight portfolio
  weight.eq <- rep(1 / N, N)
  
  # out-of-sample performance at month j + estim.length
  oos.perf.min.var.garch[j] <- sum(oos.ret.next * weight.min.var)
  oos.perf.max.sharpe.garch[j] <- sum(oos.ret.next * weight.max.sharpe)
  oos.perf.eq.garch[j] <- sum(oos.ret.next * weight.eq)
}

# Out-of-sample returns series
# -------------------------------------------------------------------------

oos.ret.garch <- cbind(oos.perf.min.var.garch, oos.perf.eq.garch, oos.perf.max.sharpe.garch)
oos.ret.garch <- xts(oos.ret.garch, order.by = index(returns)[(estim.length + 1):nrow(returns)])

colnames(oos.ret.garch) <- c("Minimum Variance (GARCH)", "Equally Weighted", "Maximum Sharpe ratio (GARCH)")

table.AnnualizedReturns(oos.ret.garch)

chart.CumReturns(oos.ret.garch, wealth.index = TRUE, legend.loc = "topleft",
                 main = "Out-of-sample cumulative performance (GARCH covariance)")

#Comparaison Static / GARCH 
# -------------------------------------------------------------------------

oos.compare <- merge(
  oos.ret.static[, "Minimum Variance"],
  oos.ret.static[, "Maximum Sharpe ratio"],
  oos.ret.garch[, "Minimum Variance (GARCH)"],
  oos.ret.garch[, "Maximum Sharpe ratio (GARCH)"]
)

colnames(oos.compare) <- c(
  "Minimum Variance (Static)",
  "Maximum Sharpe ratio (Static)",
  "Minimum Variance (GARCH)",
  "Maximum Sharpe ratio (GARCH)"
)

table.AnnualizedReturns(oos.compare)

chart.CumReturns(oos.compare, wealth.index = TRUE, legend.loc = "topleft",
                 main = "Static vs GARCH covariance")