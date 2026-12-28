skip_if_offline()
skip_if(as.logical(Sys.getenv("SKIP_NP_SERVER_TESTS")))

test_that("neuronbridger works", {

  expect_is(nb.a <- neuronbridge_avoid("542634818","754538881"), 'data.frame')

  expect_is(nb.a <- neuronbridge_predict_split("R84D10","R26B04"), 'data.frame')

  expect_is(nb.mip <- neuronbridge_mip("542634818"), 'array')

  expect_is(scan.mip <- scan_mip("542634818",sleep=0.1,type="id"), NULL)

  unlink(unlist(options("neuronbridger")), recursive = TRUE)

})

test_that("the current (v3) release works for a GAL4 line", {

  expect_match(neuronbridger:::neuronbridge_version(), "^v[0-9]+_[0-9]+_[0-9]+$")

  info <- neuronbridge_info("R84C10", version = "v3_10_0")
  expect_equal(unique(info$publishedName), "R84C10")
  expect_true(all(c("Brain", "VNC") %in% info$anatomicalArea))
  expect_match(info$imageURL, "CDM_[0-9]\\.png$")

  brain <- subset(info, anatomicalArea == "Brain")
  hits <- neuronbridge_hits(brain$nb.id[1], version = "v3_10_0")
  expect_false(is.unsorted(-hits$normalizedScore))
  expect_true(any(grepl("^hemibrain:v1.2.1:[0-9]+$", hits$publishedName)))
  expect_true(any(grepl("^flywire_fafb:v783:[0-9]+$", hits$publishedName)))
  expect_true("FB6Z" %in% hits$neuronType)

})

test_that("older releases can still be requested", {

  info <- neuronbridge_info("R84C10", version = "v2_1_1")
  expect_equal(unique(info$publishedName), "R84C10")
  expect_match(info$imageURL, "\\.png$")

})

test_that("an image with no matches gives an empty result", {

  # an R87C08 MCFO channel
  expect_equal(nrow(neuronbridge_hits("3005426535713214475", version = "v3_10_0")), 0)

})
