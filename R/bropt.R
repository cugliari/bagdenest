#' @export
#' @title Choose optimal number of classes (breaks)
#' @description Choose optimal number of classes (breaks)
#' @param x A numeric vector of observations
#' @return A list containing the optimal number of classes
#'  optimal number of classes (breaks)
bropt=function(x){
  Mgrid <- 2:(5 * floor(sqrt(length(x))))
  J     <- numeric(length(Mgrid))
  for(m in seq_along(Mgrid)) {
    J[m] <- riskhist(obs=x, Mgrid[m], xlim = c(min(x)-0.5, max(x)+0.5))
  }
  list(opt=Mgrid[which.min(J)])
}
