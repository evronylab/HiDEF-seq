#!/usr/bin/env -S Rscript --vanilla

# Prepare a chromgroup's reusable masks, coverage, genome tracker and statistics.
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(GenomicRanges)
  library(BSgenome)
  library(plyranges)
  library(configr)
  library(rtracklayer)
  library(qs2)
  library(tidyverse)
})
setDTthreads(1L)
source(Sys.which("sharedFunctions.R"))
source(Sys.which("filterResources.R"))
options(warn = 2)

option_list <- list(
  make_option(c("-c", "--config"), type = "character"),
  make_option(c("-i", "--individual_id"), type = "character"),
  make_option(c("-g", "--chromgroup"), type = "character"),
  make_option(c("-v", "--filtergroup"), type = "character"),
  make_option(c("-o", "--output"), type = "character")
)
opt <- parse_args(OptionParser(option_list = option_list))
required <- c("config", "individual_id", "chromgroup", "filtergroup", "output")
if(any(vapply(required, function(name) is.null(opt[[name]]), logical(1))))
  stop("A configuration, individual, chromgroup, filtergroup and output directory are required", call. = FALSE)

yaml.config <- suppressWarnings(read.config(opt$config))
BSgenome_name <- get_bsgenome_name(yaml.config)
suppressPackageStartupMessages(library(BSgenome_name, character.only = TRUE,
                                       lib.loc = reference_cache_dir(yaml.config)))
genome <- get(BSgenome_name)
config <- genome_filter_config(yaml.config, genome, opt$individual_id, opt$chromgroup, opt$filtergroup)
prepare_filter_resources(yaml.config, genome, config, opt$output)
