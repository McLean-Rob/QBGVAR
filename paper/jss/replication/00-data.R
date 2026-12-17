## Data used in the application: pesaranData (BGVAR / QBGVAR), 28 countries, 1979Q2-2019Q4,
## transformed to stationary growth rates and rates in percent.
library("QBGVAR")
data("pesaranData", package = "QBGVAR")

to_growth <- function(x) {
  x <- as.matrix(x); n <- nrow(x)
  d <- cbind(
    y  = 400 * diff(x[, "y"]),          # real GDP growth, annualized q/q, percent
    Dp = 400 * x[-1, "Dp"],             # CPI inflation, annualized, percent
    r  = if ("r"  %in% colnames(x)) 400 * diff(x[, "r"]),   # change in short rate, pp p.a.
    lr = if ("lr" %in% colnames(x)) 400 * diff(x[, "lr"]),  # change in long rate, pp p.a.
    ep = if ("ep" %in% colnames(x)) 100 * diff(x[, "ep"]),  # real depreciation vs USD, percent q/q
    eq = if ("eq" %in% colnames(x)) 100 * diff(x[, "eq"])   # real equity return, percent q/q
  )
  ts(d, start = c(1979, 3), frequency = 4)
}
growthData <- lapply(pesaranData, to_growth)

## Link matrices: the US model is the dominant unit and does not include foreign financial variables
## (Dees, di Mauro, Pesaran and Smith, 2007): the financial weights have a zero row for the US.
## Real exchange rates against the US dollar are not used as weakly exogenous variables.
W.fin <- W.8016; W.fin["US", ] <- 0
Wlist <- list(real = W.8016, fin = W.fin)
expert <- list(variable.list = list(real = c("y", "Dp", "ep"), fin = c("r", "lr", "eq")), Wex.restr = "ep")
