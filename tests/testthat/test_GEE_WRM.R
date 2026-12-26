context('Test GEE and WRM outputs')

test_that('Coefficient estimates + SEs are as expected', {
  skip_on_cran()
  data(musdata)
  coords <- musdata [ ,4:5]

  formula <- as.formula(musculus ~ pollution + exposure)

  mgee <- GEE(formula, family = "poisson", data = musdata,
              coord = coords, corstr = "fixed", plot = FALSE, scale.fix = FALSE)

  mwrm <- WRM(musculus ~ pollution + exposure, family = "poisson",
              data = musdata, coord = coords, level = 1, plot = F)
  expect_equal(as.vector(mgee$b), c(-1.904747, 3.362160, -1.463483),
               tolerance = 1e-7)
  expect_equal(as.vector(mwrm$b), c(-1.935992, 3.184136, -1.228579),
               tolerance = 1e-7)
  expect_equal(as.vector(mgee$s.e.), c(1.3109113, 0.9141623, 0.8801014),
               tolerance = 1e-7)
  expect_equal(as.vector(mwrm$s.e.), c(1.917704, 1.225106, 1.506331),
               tolerance = 1e-7)

  expect_true(is.list(mgee))
  expect_is(mgee, 'GEE')
  expect_true(is.list(mwrm))
  expect_is(mwrm, 'WRM')

  expect_is(mgee$plot, 'ggplot')
  expect_is(mwrm$plot, 'ggplot')
})

test_that('predict.GEE and .WRM interact properly with parent functions',{
  skip_on_cran()
  data(musdata)
  coords <- musdata [ ,4:5]

  formula <- as.formula(musculus ~ pollution + exposure)

  mgee <- GEE(formula, family = "poisson", data = musdata,
              coord = coords, corstr = "fixed", plot = F, scale.fix = FALSE)


  mwrm <- WRM(musculus ~ pollution + exposure, family = "poisson",
              data = musdata, coord = coords, level = 1, plot = FALSE)
  expect_match(class(predict.GEE(mgee, newdata = musdata)), 'numeric')
  expect_match(class(predict.WRM(mwrm, newdata = musdata,
                                 sm = TRUE, newcoord = coords)), 'numeric')
  expect_match(class(predict.WRM(mwrm, newdata = musdata)), 'numeric')

  expect_equal(predict.GEE(mgee, newdata = musdata), mgee$fitted,
               tolerance = 1e-5)
  expect_equal(predict.WRM(mwrm, newdata = musdata), as.vector(mwrm$fitted),
               tolerance = 1e-5)

})

test_that('fails correctly', {
  skip_on_cran()
  data(musdata)
  coords <- musdata [ ,4:5]
  # rm(formula)

  expect_error(GEE(formula, family = "poisson", data = musdata,
               coord = coords, corstr = "fixed", plot = FALSE, scale.fix = FALSE),
               "formula: specified notation is missing")

  formula <- as.formula(musculus ~ pollution + exposure)

  expect_warning(GEE(formula, family = "poisson", data = musdata,
                  coord = coords, corstr = "fixed",
                  plot = TRUE, scale.fix = FALSE,
                  customize_plot = theme(axis.title = element_blank())),
                 regexp = '"customize_plot" and')


  coord <- cbind(rnorm(400), runif(400))

  expect_error(GEE(formula, family = "poisson", data = musdata,
                   coord = coord, plot = FALSE),
               "coordinates not integer")

  coord <- cbind(round(runif(300)), round(runif(300)))

  expect_error(GEE(musculus ~ pollution + exposure, family = "poisson",
               data = musdata, coord = coord, plot = F),
               "length of data does not match length of coordinates")


  coord <- cbind(rnorm(400), runif(400))

  expect_error(WRM(formula, family = "poisson", data = musdata,
                   coord = coord,plot = F),
               "coordinates not integer")

  coord <- cbind(round(runif(300)), round(runif(300)))

  expect_error(WRM(musculus ~ pollution + exposure, family = "poisson",
                   data = musdata, coord = coord, plot = F),
               "length of data does not match length of coordinates")

})


test_that("GEE's alternative corr+error structures work",{
  data(musdata)
  coords<- musdata[,4:5]

  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="exchangeable", cluster = 2,
            plot=F)

  expect_equal(as.vector(mgee$b), c(-1.539848, 3.783996, -2.34400),
               tolerance = 1e-7)
  expect_equal(as.vector(mgee$s.e.), c(.8850701, .8142585, .7519995),
               tolerance = 1e-7)


  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="quadratic", cluster = 2,
            plot=F)

  expect_equal(as.vector(mgee$b), c(-1.778806, 3.999191, -2.336889),
               tolerance = 5e-7)
  expect_equal(as.vector(mgee$s.e.), c(.8890819, .7705253, .7116026),
               tolerance = 1e-7)


  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="independence",
            plot=F)

  mglm<-glm(musculus ~ pollution + exposure, family = poisson(),
            data = musdata)

  expect_equal(as.vector(mgee$b), as.vector(mglm$coefficients),
               tolerance = 1e-7)
  expect_equal(as.vector(mgee$s.e.),
               as.vector(summary(mglm)$coefficients[ ,2]),
               tolerance = 1e-7)


  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="exchangeable", cluster = 3,
            plot=F)

  expect_equal(as.vector(mgee$b), c(-1.671703, 4.092487, -2.51481),
               tolerance = 1e-6)
  expect_equal(as.vector(mgee$s.e.), c(0.963654, .8203059, .6312397),
               tolerance = 1e-7)


  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="quadratic", cluster = 3,
            plot=F)

  expect_equal(as.vector(mgee$b), c(-2.715358, 4.492083, -1.850096),
               tolerance = 1e-7)
  expect_equal(as.vector(mgee$s.e.), c(.9045938, .8047187, .5717413),
               tolerance = 1e-7)


  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="exchangeable", cluster = 4,
            plot=F)

  expect_equal(as.vector(mgee$b), c(-1.685432, 3.237147, -1.620231),
               tolerance = 1e-6)
  expect_equal(as.vector(mgee$s.e.), c(.7889265, 1.1213838, .8657069),
               tolerance = 1e-7)

  mgee<-GEE(musculus ~ pollution + exposure, "poisson", musdata,
            coord=coords, corstr="quadratic", cluster = 4,
            plot=F)

  expect_equal(as.vector(mgee$b), c(-2.303986, 3.829125, -1.660454),
               tolerance = 1e-7)
  expect_equal(as.vector(mgee$s.e.), c(1.1420045, .9939361, .6020102),
               tolerance = 1e-7)



})

test_that("GEE handles non-positive or non-decaying spatial autocorrelation when corstr = 'fixed'", {
  skip_on_cran()
  coords <- as.matrix(expand.grid(x = 1:10, y = 1:10))
  n <- nrow(coords)

  # Case 1: ac01 < 0 and ac05 > 0 (issue #32)
  set.seed(1)
  x1 <- rnorm(n)
  y1 <- rnorm(n)
  dat1 <- data.frame(y = y1, x1 = x1)
  expect_warning(
    m1 <- GEE(y ~ x1, family = "gaussian", data = dat1,
              coord = coords, corstr = "fixed", plot = FALSE),
    regexp = "non-positive or non-finite"
  )
  m1_ind <- GEE(y ~ x1, family = "gaussian", data = dat1,
                coord = coords, corstr = "independence", plot = FALSE)
  expect_is(m1, "GEE")
  expect_equal(m1$w.ac, c(0, 1))
  expect_equal(as.vector(m1$b), as.vector(m1_ind$b), tolerance = 1e-7)
  expect_true(all(is.finite(m1$s.e.)))
  expect_true(is.finite(m1$QIC))

  # Case 2: ac01 < 0 and ac05 <= 0 (checkerboard negative autocorrelation)
  set.seed(1)
  x2 <- rnorm(n)
  y2 <- (-1)^(coords[, 1] + coords[, 2]) * 2 + x2 + rnorm(n, sd = 0.1)
  dat2 <- data.frame(y = y2, x1 = x2)
  expect_warning(
    m2 <- GEE(y ~ x1, family = "gaussian", data = dat2,
              coord = coords, corstr = "fixed", plot = FALSE),
    regexp = "non-positive or non-finite"
  )
  expect_is(m2, "GEE")
  expect_equal(m2$w.ac, c(0, 1))
  expect_true(all(is.finite(m2$b)))
  expect_true(all(is.finite(m2$s.e.)))

  # Case 3: 0 < ac01 <= ac05 (non-decaying autocorrelation between lags 1 and 5)
  set.seed(1)
  x3 <- rnorm(n)
  y3 <- cos(2 * pi * coords[, 1] / 2.5) + x3 + rnorm(n, sd = 0.05)
  dat3 <- data.frame(y = y3, x1 = x3)
  expect_warning(
    m3 <- GEE(y ~ x1, family = "gaussian", data = dat3,
              coord = coords, corstr = "fixed", plot = FALSE),
    regexp = "not less than lag-1 autocorrelation"
  )
  expect_is(m3, "GEE")
  expect_equal(m3$w.ac[2], 1)
  expect_true(all(is.finite(m3$b)))
  expect_true(all(is.finite(m3$s.e.)))
})



