context("Test backfitting with greedy_Kmax = 1")

test_that(paste("Backfitting with greedy_Kmax = 1 should produce the ",
                "same result with and without extrapolation"),{

  # This is a test that failed in a previous version (see for example
  # commit id eab6b7f).

  set.seed(1) 
  var_type <- 1 # You could also do var_type = 2.
  n <- 20
  m <- 40
  L <- matrix(rnorm(n),n,1)
  F <- matrix(rnorm(m),m,1)
  Y <- tcrossprod(L,F) + matrix(rnorm(n*m,sd = 0.1),n,m)

  # Greedy initialization.
  capture.output(
    init <- flash(Y,greedy_Kmax = 1,var_type = var_type,S = 0.01,
                ebnm_fn = ebnm_normal,backfit = FALSE,
                verbose = 2))

  # With extrapolate = TRUE.
  capture.output(
    fit1 <- flash_backfit(init,extrapolate = TRUE,maxiter = 1000,
                          tol = 1e-12,verbose = 2))

  # With extrapolate = FALSE.
  capture.output(
    fit2 <- flash_backfit(init,extrapolate = FALSE,maxiter = 1000,
                          tol = 1e-12,verbose = 2))

  expect_equal(fit1$elbo,fit2$elbo,scale = 1,tolerance = 1e-6)
  expect_equal(fit1$residuals_sd,fit2$residuals_sd,scale = 1,
               tolerance = 1e-6)

  Y1 <- with(fit1,tcrossprod(L_pm,F_pm))
  Y2 <- with(fit2,tcrossprod(L_pm,F_pm))
  expect_equal(Y1,Y2,scale = 1,tolerance = 1e-6)
})
