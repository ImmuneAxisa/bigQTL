test_that("device selection diagnoses explicit unavailable hardware", {
  skip_if_not_installed("torch")
  if (!torch::torch_is_installed()) skip("libtorch required")
  expect_identical(torchqtl_device(), "cpu")
  expect_error(torchqtl_device("cuda:-1"), "device must")
  expect_error(torchqtl_device("mps", "float64"), "float32")
  if (!torch::cuda_is_available()) expect_error(torchqtl_device("cuda"), "unavailable")
  has_mps <- "backends_mps_is_available" %in% getNamespaceExports("torch") &&
    torch::backends_mps_is_available()
  if (!has_mps) expect_error(torchqtl_device("mps"), "unavailable")
  if (!torch::cuda_is_available() && !has_mps)
    expect_identical(torchqtl_device("auto"), "cpu")
})
