# Resolve explicit requests before preparing inputs or opening result files.
# A concrete CUDA index also makes the effective placement visible in results.
torchqtl_device <- function(device = NULL, dtype = "float32") {
  if (is.null(device)) device <- "cpu"
  if (!is.character(device) || length(device) != 1L || is.na(device) ||
      !grepl("^(auto|cpu|mps|cuda(:[0-9]+)?)$", device))
    stop("device must be cpu, cuda, cuda:N, mps or auto", call. = FALSE)
  if (!requireNamespace("torch", quietly = TRUE))
    stop("Install R torch and its runtime to use engine = 'torch'", call. = FALSE)
  if (!torch::torch_is_installed())
    stop("Install the libtorch runtime with torch::install_torch()", call. = FALSE)
  has_mps <- function() {
    "backends_mps_is_available" %in% getNamespaceExports("torch") &&
      torch::backends_mps_is_available()
  }
  if (device == "auto") {
    if (torch::cuda_is_available()) device <- "cuda"
    else if (dtype == "float32" && has_mps()) device <- "mps"
    else device <- "cpu"
  }
  if (device == "mps") {
    if (dtype != "float32") stop("Apple MPS requires float32", call. = FALSE)
    if (!has_mps()) stop("Apple MPS is unavailable in this R torch runtime", call. = FALSE)
  }
  if (startsWith(device, "cuda")) {
    if (!torch::cuda_is_available()) stop("CUDA is unavailable in this R torch runtime", call. = FALSE)
    index <- if (device == "cuda") 0 else as.numeric(sub("^cuda:", "", device))
    if (!is.finite(index) || index >= torch::cuda_device_count())
      stop("Requested CUDA device index is unavailable", call. = FALSE)
    device <- paste0("cuda:", as.integer(index))
  }
  device
}
