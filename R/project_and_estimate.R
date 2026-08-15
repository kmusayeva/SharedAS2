#' Extracts the first \code{j} dominating eigenvectors \code{Wj}, computes the rank-j reconstruction of the data and applies the given test function on the reconstructed data.
#'
#' @param evectors Matrix of eigenvectors
#' @param fn Test function
#' @param X Matrix of input data
#' @param num_dim Number of dominating eigenvectors
#' @param which_distr Data distribution
#' @param norm_params Normalization parameters
#' @param params List of additional parameter to be passed to to the test function
#' @noRd
#' @return List of dominating eigenspace \code{W1} and the function estimations \code{Yest} on the reconstructed data
project_and_estimate <- function(evectors, fn, X, num_dim, which_distr, sample_orth, norm_params, params) {

  num_orth_sample <- nrow(sample_orth) # number of samples in the inactive direction

  W1 <- evectors[, 1:num_dim] # active direction

  Xa <- X %*% W1 %*% t(W1)

  if(num_dim < ncol(X)) {

        W2 <- evectors[, (num_dim+1):ncol(evectors)] # inactive direction

        Yest <- 0

        W2prime <- W2 %*% t(W2)

        Xia <- sample_orth%*%t(W2prime)

        for (iM in 1:num_orth_sample) {

          X_approx <- t(apply(Xa, 1, function(x) x + Xia[iM,]))

          Yest <- Yest + wrapper(X_approx, fn, which_distr, norm_params, params)

        }

        Yest <- Yest / num_orth_sample

      }

  else  Yest <- wrapper(Xa, fn, which_distr, norm_params, params)

  return(list(W1 = W1, Yest = Yest))

  }
