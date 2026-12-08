dir.create("data", showWarnings = FALSE)

commit <- "38c8abfba1d329dcef9d099bc0351f8f293ac307"
base_url <- paste0(
  "https://raw.githubusercontent.com/YOU-k/voomByGroup/",
  commit, "/"
)

download.file(
  paste0(base_url, "data/pbmc_pb.rds"),
  destfile = "data/pbmc_pb.rds",
  mode = "wb"
)

download.file(
  paste0(base_url, "voomByGroup.R"),
  destfile = "data/voomByGroup.R",
  mode = "wb"
)

files <- c("data/pbmc_pb.rds", "data/voomByGroup.R")
print(file.info(files)["size"])