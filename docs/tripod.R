set.seed(0)
n <- 100000
x <- runif(n, -1, 1)
y <- runif(n, -1, 1)
z <- runif(n, -1, 1)
positive <- 1 + 2*x*y*z > x^2 + y^2 + z^2
inside <- x*y*z >= 0 & abs(x*y) <= abs(z) &
          abs(x*z) <= abs(y) & abs(y*z) <= abs(x)
mean(inside[positive])

tripod <- function(a) {
  diag(1 - a^2) + tcrossprod(a)
}

sample_cor <- function(n, seed) {
  set.seed(seed)
  R <- tripod(c(0.9, 0.8, 0.6))
  cor(MASS::mvrnorm(n, rep(0, 3), R))
}

small <- sample_cor(10, 1)
large <- sample_cor(1000, 0)

boundary <- function(S, i) {
  a <- S[, i]
  tripod(a)
}

score <- function(S, R) {
  -log(det(R)) - sum(diag(solve(R, S)))
}

scores <- function(S) {
  sapply(1:3, function(i) score(S, boundary(S, i)))
}

print(small)
print(large)
print(scores(small))
print(scores(large))
print(score(large, large))

em <- function(S, steps) {
  a <- rep(0.5, 3)
  psi <- rep(0.75, 3)
  for (i in seq_len(steps)) {
    v <- 1 / (1 + sum(a^2 / psi))
    b <- v * a / psi
    cross <- drop(S %*% b)
    second <- v + sum(b * cross)
    a <- cross / second
    psi <- diag(S) - a * cross
  }
  tcrossprod(a) + diag(psi)
}

compare <- function(S) {
  sapply(c(10, 100, 1000), function(k) score(S, em(S, k)))
}

print(compare(small))
print(compare(large))
