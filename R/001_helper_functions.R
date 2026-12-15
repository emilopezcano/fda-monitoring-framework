# Helper Functions

#' Create a functional matrix from the data
#'
#' @param .data data.frame with the input data 
#' @param orden_estaciones vector with the order of the stations
#'
#' @returns a data.frame with the aggregated functional matrix
#'
#' @export
#' @examples
#' 
create_functional_matrix <- function(.data, orden_estaciones) {
  matriz <- dcast(
    .data,
    estacion ~ hora,
    value.var = "concentracion_horaria",
    fun.aggregate = mean
  )
  matriz <- matriz[
    match(orden_estaciones, matriz$estacion),
  ]
  return(matriz)
}


#' Interpolate missing values in a matrix
#'
#' @param .data data.frame with the input data
#'
#' @returns a data.frame with the interpolated matrix
#'
#' @export
#' @examples
interpolate_matrix <- function(.data) {
  int_matrix <- t(
    apply(
      .data[, -1],
      1,
      na_interpolation
    )
  )
  rownames(int_matrix) <- .data$estacion
  return(int_matrix)
}

#' Create a function to simulate functional data with a given trend, variance, 
#' and correlation structure
#'
#' @param t vector of time points
#' @param var.teor variance of the functional data
#' @param trend.teor trend of the functional data
#' @param corr.teor correlation structure of the functional data
#' @param rho autocorrelation parameter
#'
#' @returns a function that generates simulated functional data
#'
#' @export
#' @examples
func.sim.set <- function(
  t,
  var.teor = 1,
  trend.teor,
  corr.teor,
  rho = 0
) {
  mdata <- length(t)

  sd.teor <- sqrt(as.numeric(var.teor))

  if (rho != 0) {
    corr.teor <- corr.teor *
      sqrt((1 + rho) / (1 - rho))
  }

  C <- svd(t(corr.teor))

  L.corr.teor <- C$u %*% diag(sqrt(C$d))

  func.sim <- function(rep) {
    err.norm <- matrix(
      rnorm(mdata * rep),
      nrow = mdata
    )

    data.err <- L.corr.teor %*% err.norm

    if (rho != 0) {
      data.err[, 1] <-
        data.err[, 1] *
        sqrt((1 - rho) / (1 + rho))

      for (i in 2:rep) {
        data.err[, i] <-
          rho * data.err[, i - 1] + (1 - rho) * data.err[, i]
      }
    }

    res <- as.numeric(trend.teor) + data.err

    return(res)
  }

  return(func.sim)
}

#' Plot the depth chart and the FDA chart
#'
#' @param res list with the results of the FDA analysis
#'
#' @returns a ggplot object with the depth chart and the FDA chart
#'
#' @export
#' @examples
plot_depth <- function(res) {
  df <- as.data.frame(res$fdata$data)

  df$Curve <- factor(seq_len(nrow(df)))

  df_long <-
    pivot_longer(
      df,
      -Curve,
      names_to = "Hour",
      values_to = "Value"
    )

  df_long$Hour <- as.numeric(df_long$Hour)

  med <-
    data.frame(
      Hour = res$fdata$argvals,
      Value = as.numeric(res$fmed$data)
    )

  env <-
    data.frame(
      Hour = res$fdata$argvals,
      Lower = as.numeric(res$fmin$data),
      Upper = as.numeric(res$fmax$data)
    )

  if (length(res$out) > 0) {
    out_df <-
      df_long %>%
      filter(Curve %in% res$out)
  } else {
    out_df <- NULL
  }

  p1 <-
    ggplot() +

    geom_line(
      data = df_long,
      aes(Hour, Value, group = Curve),
      colour = "grey70",
      linewidth = .4
    ) +

    geom_line(
      data = env,
      aes(Hour, Lower),
      colour = "red",
      linetype = 2,
      linewidth = .8
    ) +

    geom_line(
      data = env,
      aes(Hour, Upper),
      colour = "red",
      linetype = 2,
      linewidth = .8
    ) +

    geom_line(
      data = med,
      aes(Hour, Value),
      colour = "blue",
      linewidth = 1
    ) +

    {
      if (length(res$out) > 0) {
        geom_line(
          data = out_df,
          aes(Hour, Value, group = Curve),
          colour = "black",
          linetype = 3,
          linewidth = .8
        )
      }
    } +

    labs(
      title = "Phase I: FDA Chart",
      x = expression(t),
      y = expression(X(t))
    ) +

    theme_bw() +

    theme(
      plot.title = element_text(size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 11),
      legend.position = "none"
    )
  p1 <- p1 +
    coord_cartesian(clip = "off") +
    theme(
      plot.margin = margin(10, 10, 10, 10)
    )

  p1 <- p1 +

    # Calibration
    annotate(
      "segment",
      x = 2,
      xend = 3,
      y = -1,
      yend = -1,
      colour = "grey70",
      linewidth = 0.8
    ) +
    annotate(
      "text",
      x = 3.3,
      y = -1,
      label = "Calibration",
      hjust = 0,
      size = 3
    ) +

    annotate(
      "segment",
      x = 8,
      xend = 9,
      y = -1,
      yend = -1,
      colour = "blue",
      linewidth = 1
    ) +
    annotate(
      "text",
      x = 9.3,
      y = -1,
      label = "Median (deepest)",
      hjust = 0,
      size = 3
    ) +

    # Envelope
    annotate(
      "segment",
      x = 16,
      xend = 17,
      y = -1,
      yend = -1,
      colour = "red",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    annotate(
      "text",
      x = 17.3,
      y = -1,
      label = "Envelope 99%",
      hjust = 0,
      size = 3
    )

  depth <-
    data.frame(
      Curve = seq_along(res$Depth),

      Depth = res$Depth
    )

  p2 <-
    ggplot(
      depth,
      aes(Curve, Depth)
    ) +

    geom_line() +

    geom_point(size = 2) +

    geom_hline(
      yintercept = res$LCL,
      colour = "red",
      linetype = 2
    ) +

    labs(
      title = "Phase I: Depth Chart",
      x = "Curve index",
      y = "Depth"
    ) +

    theme_bw() +

    theme(
      plot.title = element_text(size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 11)
    )

  p1 + p2
}

#Explicit implementation of the statistic
# 
# fda_stats_pkg <- function(x, y = NULL, mu = 0, step_size = 0, tol = 0,
#                           use_correction = FALSE, paired = FALSE,
#                           var_floor = 0, var_rule = c("floor", "exclude")) {
#   var_rule <- match.arg(var_rule)
#   if (!is.numeric(var_floor) || length(var_floor) != 1 || var_floor < 0)
#     stop("var_floor must be a non-negative numeric value.")
#   
#   x  <- as.matrix(x); p <- ncol(x); n1 <- nrow(x)
#   two <- !is.null(y) && NROW(y) > 0
#   if (two) {
#     y <- as.matrix(y); n2 <- nrow(y)
#     if (ncol(y) != p) stop("x and y must have the same number of columns.")
#   } else n2 <- 0L
#   if (!(length(mu) %in% c(1, p))) stop("mu must be a vector of length 1 or p")
#   if (!two && n1 < 2) stop("One-sample case: at least two curves are required (N >= 2)")
#   if (two && (n1 < 1 || n2 < 1 || n1 + n2 < 3)) stop("Two-sample case: the sample sizes must satisfy Na >= 1, Nb >= 1, and Na + Nb >= 3.")
#   
#   # Paired data
#   if (paired && two) {
#     if (n1 != n2) stop("Datos pareados: ambas muestras deben tener el mismo número de curvas.")
#     x   <- x - y
#     y   <- NULL
#     two <- FALSE
#     n2  <- 0L
#   }
#   
#   
#   cov0 <- function(z) if (nrow(z) == 1) matrix(0, ncol(z), ncol(z)) else stats::cov(z)
#   
#   d <- colMeans(x) - rep_len(mu, p)
#   S <- cov0(x)
#   if (two) {
#     d <- d - colMeans(y)
#     S <- ((n1 - 1) * S + (n2 - 1) * cov0(y)) / (n1 + n2 - 2)
#   }
#   d0 <- d                            
#   v0 <- diag(S)                        
#   
#   # Integration weights 
#   if (step_size != 0) {
#     w <- rep(step_size, p); w[c(1, p)] <- step_size / 2
#     sw <- sqrt(w)
#     d  <- d * sw
#     S  <- S * outer(sw, sw)
#   }
#   
#   # Spectral pseudoinverse
#   e    <- eigen(S, symmetric = TRUE)                  
#   rmax <- min(p, n1 + (if (two) n2 else 1L) - 2L)     
#   top  <- e$values[seq_len(rmax)]
#   tr   <- sum(top)
#   k    <- max(sum(top >= tol * tr), min(2L, rmax))    
#   lk   <- e$values[seq_len(k)]
#   Vk   <- e$vectors[, seq_len(k), drop = FALSE]
#   
# 
#   fac <- if (!two) n1 else (as.numeric(n1) * n2) %/% (n1 + n2)
#   Tsq <- sum(crossprod(Vk, d)^2 / lk) * fac
#   
#   if (use_correction) {
#     t1  <- sum(lk)
#     t2  <- (sum(lk^2) - t1^2 / k) * k^2 / ((k - 1) * (k + 2))
#     df1 <- min(k, p); df2 <- abs(p - k) + 1
#     Tsq <- Tsq * t1^2 * df2 / (t2 * k * p * df1)
#   }
#   
#   # Standardized statistics with an explicit rule for handling near-zero variances.
#   
#   thr     <- var_floor * max(v0)
#   low     <- v0 < thr                  
#   n_floor <- sum(low)
#   if (var_rule == "floor") {
#     v_eff <- pmax(v0, thr)
#     keep  <- rep(TRUE, p)
#   } else {
#     v_eff <- v0
#     keep  <- !low
#     if (!any(keep)) stop("All grid points have near-zero variance")
#   }
#   z <- abs(d0[keep]) / sqrt(v_eff[keep])
#   
#   c(Hotelling = Tsq,
#     L1 = sum(abs(d)), L2 = sum(d^2), Linf = max(abs(d)),
#     StdL1 = sum(z), StdL2 = sum(z^2), StdLinf = max(z),
#     rank = k, min_var = min(v0), min_var_ratio = min(v0) / max(v0),
#     n_floor = n_floor)
# }

fda_stats_pkg <- function(x, y = NULL, mu = 0, step_size = 0, tol = 0,
                          use_correction = FALSE, paired = FALSE,
                          var_floor = 1e-8) {
  if (!is.numeric(var_floor) || length(var_floor) != 1 || is.na(var_floor) ||
      var_floor < 0 || var_floor >= 1)
    stop("var_floor must be a numeric value in [0, 1).")
  
  x  <- as.matrix(x); p <- ncol(x); n1 <- nrow(x)
  two <- !is.null(y) && NROW(y) > 0
  if (two) {
    y <- as.matrix(y); n2 <- nrow(y)
    if (ncol(y) != p) stop("x and y must have the same number of columns.")
  } else n2 <- 0L
  if (!(length(mu) %in% c(1, p))) stop("mu must be a vector of length 1 or p")
  if (!two && n1 < 2) stop("One-sample case: at least two curves are required (N >= 2)")
  if (two && (n1 < 1 || n2 < 1 || n1 + n2 < 3))
    stop("Two-sample case: the sample sizes must satisfy Na >= 1, Nb >= 1, and Na + Nb >= 3.")
  
  # Paired data
  if (paired && two) {
    if (n1 != n2) stop("Paired data: both samples must have the same number of curves.")
    x   <- x - y
    y   <- NULL
    two <- FALSE
    n2  <- 0L
  }
  
  cov0 <- function(z) if (nrow(z) == 1) matrix(0, ncol(z), ncol(z)) else stats::cov(z)
  
  d <- colMeans(x) - rep_len(mu, p)
  S <- cov0(x)
  if (two) {
    d <- d - colMeans(y)
    S <- ((n1 - 1) * S + (n2 - 1) * cov0(y)) / (n1 + n2 - 2)
  }
  d0 <- d                              
  v0 <- diag(S)                        
  

  if (step_size != 0) {
    w <- rep(step_size, p); w[c(1, p)] <- step_size / 2
    sw <- sqrt(w)
    d  <- d * sw
    S  <- S * outer(sw, sw)
  }
  

  e    <- eigen(S, symmetric = TRUE)
  rmax <- min(p, n1 + (if (two) n2 else 1L) - 2L)
  top  <- e$values[seq_len(rmax)]
  tr   <- sum(top)
  k    <- max(sum(top >= tol * tr), min(2L, rmax))
  lk   <- e$values[seq_len(k)]
  Vk   <- e$vectors[, seq_len(k), drop = FALSE]
  

  fac <- if (!two) n1 else (as.numeric(n1) * n2) %/% (n1 + n2)
  Tsq <- sum(crossprod(Vk, d)^2 / lk) * fac
  
  if (use_correction) {
    t1  <- sum(lk)
    t2  <- (sum(lk^2) - t1^2 / k) * k^2 / ((k - 1) * (k + 2))
    df1 <- min(k, p); df2 <- abs(p - k) + 1
    Tsq <- Tsq * t1^2 * df2 / (t2 * k * p * df1)
  }
  

  vmax <- max(v0)
  if (!is.finite(vmax) || vmax <= 0)
    stop("All pointwise variances are zero: standardized statistics are undefined.")
  
  thr     <- max(var_floor, .Machine$double.eps) * vmax   
  n_floor <- sum(v0 <= thr)
  z       <- abs(d0) / sqrt(pmax(v0, thr))
  
  c(Hotelling = Tsq,
    L1 = sum(abs(d)), L2 = sum(d^2), Linf = max(abs(d)),
    StdL1 = sum(z), StdL2 = sum(z^2), StdLinf = max(z),
    rank = k, min_var = min(v0), min_var_ratio = min(v0) / vmax,
    n_floor = n_floor)
}


# Calendar Rule

festivos_2020 <- as.Date(c(
  "2020-01-01", # New Year's Day
  "2020-01-06", # Epiphany
  "2020-04-09", # Maundy Thursday
  "2020-04-10"  # Good Friday
))

periodo_fase1 <- as.Date(c("2020-01-01", "2020-02-29"))
periodo_fase2 <- as.Date(c("2020-03-02", "2020-04-30"))

is_working_day <- function(fecha, holidays = festivos_2020) {
  as.POSIXlt(fecha)$wday %in% 1:5 & !(fecha %in% holidays)
}

select_working_days <- function(data, periodo) {
  data[
    fecha >= periodo[1] &
      fecha <= periodo[2] &
      is_working_day(fecha)
  ]
}

