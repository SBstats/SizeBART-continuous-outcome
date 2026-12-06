#!/usr/bin/env Rscript
# Code version of the count-mixing study: md5 of every file a task reads (protocol, runner, R/) and of the ../SizeBART
# sources, combined into one hash. From meff-study/:
#   Rscript slurm/stamp_code.R          writes CODE_VERSION (done locally before the upload)
#   Rscript slurm/stamp_code.R check    stops if CODE_VERSION does not match the code
files <- c("protocol.R", "run_task.R", sort(list.files("R", full.names = TRUE)),
           sort(c(list.files("../SizeBART/R", "[.]R$", full.names = TRUE), list.files("../SizeBART/src", "[.](cpp|h)$|^Makevars$", full.names = TRUE),
                  "../SizeBART/DESCRIPTION", "../SizeBART/NAMESPACE"), method = "radix"))
h <- paste(unname(tools::md5sum(files)), collapse = "")
tf <- tempfile(); writeLines(h, tf)
v <- paste0("meff-v1-", substr(unname(tools::md5sum(tf)), 1, 12), "-SizeBART", read.dcf("../SizeBART/DESCRIPTION")[, "Version"])
if (identical(commandArgs(TRUE), "check")) {
  cur <- if (file.exists("CODE_VERSION")) readLines("CODE_VERSION", 1) else ""
  if (!identical(cur, v)) stop("CODE_VERSION is '", cur, "' but the code gives '", v, "'", call. = FALSE)
  cat("[stamp_code] ok:", v, "\n")
} else { writeLines(v, "CODE_VERSION"); cat("[stamp_code] CODE_VERSION =", v, "\n") }
