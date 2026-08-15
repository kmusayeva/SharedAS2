#' Implements the method of Zahm et al.
#'
#'
#' @param fn Test function
#' @param X Matrix of input data
#' @param distr Data distribution
#' @param grads  Matrix of gradients
#' @param num_obj Number of objectives
#' @param norm_params List containing the mean and the standard deviation of Y (ground truth)
#' @param num_orth_sample Sample size for the orthogonal projection
#' @param seed Random seed
#' @param params List of additional parameters to be passed to the function (to be specified in a list named \code{params})
#'
#' @return Matrix of function estimations for all dimensions
#' @noRd
#' @references
#' Zahm, O., P. G. Constantine, C. Prieur, and Y. M. Marzouk (2020). Gradient-based dimension reduction of multivariate vector-valued functions. SIAM Journal on Scientific Computing 42 (1), A534–A558
Zahm <- function(fn, X, distr, grads, num_obj, norm_params, sample_orth, seed = 16, params) {

  d <- ncol(X)

  n <- distr$n

  num_orth_sample <- nrow(sample_orth)

  Result <- list()

  H_hat <- matrix(0, nrow = d, ncol = d) # represents the sum of covariance matrices

  Sigma <- if (distr$name == "norm") distr$sigma else diag(2 / sqrt(d), d)

  # calculate the sum of covariance matrices
  for (i in 1:num_obj) {

    g <- grads[, ((i - 1) * d + 1):(i * d)]

    H_hat <- H_hat + t(g) %*% g / n

    }

  Sigma_inv <- if (distr$name == "norm") inv(Sigma) else Sigma

  H_hat_sigma_geigen <- geigen(H_hat, Sigma_inv, symmetric = TRUE)

  idx <- order(H_hat_sigma_geigen$values, decreasing = T)

  H_hat_sigma_geigen$vectors <- H_hat_sigma_geigen$vectors[, idx]

  I <- diag(1, d)

  for (r in 1:d) {

    Yest <- 0

    P_r <- H_hat_sigma_geigen$vectors[,1:r] %*% t(H_hat_sigma_geigen$vectors[,1:r]) %*% Sigma_inv

    U = I - P_r

    Xa <- X %*% t(P_r)

    Xia <- sample_orth %*% t(U)

    for (iM in 1:num_orth_sample) {

      b <- t((I-P_r)%*% sample_orth[iM,])

      X_approx <- t(apply(Xa, 1, function(x)  x + Xia[iM,]))

      Yest <- Yest + wrapper(X_approx, fn, which_distr = distr$name, norm_params, params)

        }

    Yest <- Yest / num_orth_sample

    Result[[r]] <- Yest

      }

  Result

}
