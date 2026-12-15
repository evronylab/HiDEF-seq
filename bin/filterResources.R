# Genome filters are shared by chunks with the same individual, chromosomes
# and applicable rules. Read and genome rules retain their configured order.
genome_filter_config <- function(yaml.config, genome, individual, selected_chromgroup, selected_filtergroup) {
  chromosomes <- yaml.config$chromgroups %>%
    enframe() %>%
    unnest_wider(value) %>%
    filter(chromgroup == selected_chromgroup) %>%
    pull(chroms) %>%
    str_split_1(",") %>%
    str_trim()
  genome_ranges <- seqinfo(genome) %>% GRanges() %>% unname() %>%
    filter(seqnames %in% !!chromosomes)
  bam <- yaml.config$individuals %>%
    map(~ .x[c("individual_id", "germline_bam_file")]) %>%
    modify_tree(leaf = as.character) %>%
    bind_rows() %>%
    filter(individual_id == individual) %>%
    pull(germline_bam_file) %>%
    unique() %>%
    basename()
  settings <- yaml.config$filtergroups %>%
    enframe(name = NULL) %>%
    unnest_wider(value) %>%
    filter(filtergroup == selected_filtergroup)
  if(length(individual) != 1L || length(bam) != 1L || nrow(settings) != 1L)
    stop("Expected one individual, germline BAM and filtergroup", call. = FALSE)

  applies <- function(groups, selected) {
    groups == "all" | map_lgl(str_split(groups, ","), ~ selected %in% str_trim(.x))
  }
  region_rules <- function(type) {
    region_filter_config(yaml.config, type) %>%
      mutate(region_filter_threshold_file = cache_file(
        str_c(yaml.config$cache_dir, "/", basename(region_filter_file), ".bin", binsize, ".", threshold, ".bw"),
        yaml.config)) %>%
      filter(applies(applyto_chromgroups, selected_chromgroup),
             applies(applyto_filtergroups, selected_filtergroup))
  }
  list(individual = individual, bam = bam, chromgroup = selected_chromgroup,
       chromosomes = chromosomes, genome_ranges = genome_ranges, settings = settings,
       vcf_rules = yaml.config$germline_vcf_types %>% enframe(name = NULL) %>% unnest_wider(value),
       read_rules = region_rules("read_filters"), genome_rules = region_rules("genome_filters"))
}

# Keep variants from all chromosomes until per-file masks and whole-reference
# statistics have been computed. Duplicate atomized records collapse per caller.
filtered_germline_variants <- function(yaml.config, config) {
  file <- str_c(yaml.config$cache_dir, "/", config$individual, ".", config$bam, ".germline_vcf_variants.qs2")
  variants <- qs_read(cache_file(file, yaml.config)) %>% as_tibble()
  if(!nrow(variants)) {
    return(tibble(
      germline_vcf_type = character(), seqnames = character(), start = integer(), end = integer(),
      ref_plus_strand = character(), alt_plus_strand = character(), call_class = factor(),
      call_type = factor(), germline_vcf_file = factor()))
  }
  variants %>%
    group_by(germline_vcf_type) %>%
    nest() %>%
    deframe() %>%
    imap(function(x, type) {
      rules <- config$vcf_rules %>% filter(germline_vcf_type == type)
      x %>%
        filter(
          (call_class == "SBS" &
             vcf_filter_matches(FILTER, unlist(rules$SBS_FILTERS)) &
             Depth >= rules$SBS_min_Depth & GQ >= rules$SBS_min_GQ &
             VAF >= rules$SBS_min_VAF & QUAL >= rules$SBS_min_QUAL) |
          (call_class == "indel" &
             vcf_filter_matches(FILTER, unlist(rules$indel_FILTERS)) &
             Depth >= rules$indel_min_Depth & GQ >= rules$indel_min_GQ &
             VAF >= rules$indel_min_VAF & QUAL >= rules$indel_min_QUAL)
        ) %>%
        select(seqnames, start, end, ref_plus_strand, alt_plus_strand, call_class, call_type, germline_vcf_file) %>%
        distinct()
    }) %>%
    bind_rows(.id = "germline_vcf_type")
}

germline_indel_mask <- function(variants, config) {
  rules <- config$vcf_rules %>% filter(germline_vcf_type == variants$germline_vcf_type[[1L]])
  padded <- function(type, padding, allele) {
    if(is.na(padding)) return(slice(variants, 0))
    pad <- tibble(pad = padding) %>%
      extract(pad, into = c("m", "b"), regex = "m(\\d+)b(\\d+)", convert = TRUE)
    variants %>%
      filter(call_class == "indel", call_type == type) %>%
      mutate(
        padding_m = pad$m * as.integer(round(nchar(.data[[allele]]))),
        padding_b = pad$b,
        start = start - pmax(padding_m, padding_b),
        end = end + pmax(padding_m, padding_b)
      )
  }
  bind_rows(
    padded("insertion", rules$indel_ins_pad, "alt_plus_strand"),
    padded("deletion", rules$indel_del_pad, "ref_plus_strand")
  ) %>%
    makeGRangesFromDataFrame(seqinfo = seqinfo(config$genome_ranges)) %>%
    suppressWarnings() %>%
    trim() %>%
    normalize_exclusion_masks() %>%
    GenomicRanges::reduce(ignore.strand = TRUE)
}

region_filter_mask <- function(rule, genome_ranges) {
  mask <- import(rule$region_filter_threshold_file, format = "bigWig")
  seqlevels(mask) <- seqlevels(genome_ranges)
  seqinfo(mask) <- seqinfo(genome_ranges)
  suppressWarnings(resize(mask, width = width(mask) + 2 * rule$padding, fix = "center")) %>%
    trim() %>%
    normalize_exclusion_masks() %>%
    GenomicRanges::reduce(ignore.strand = TRUE)
}

# Check the applicable settings when a worker opens a bundle. The workflow's
# artifact keys identify the input files. Keep absolute cache paths out of
# this check and out of the stored statistics so a cache can be relocated.
filter_resource_settings <- function(config) {
  # Cache identities sort mapping keys, but preserve the order of rules.
  ordered_columns <- function(x) x[sort(names(x), method = "radix")]
  rules <- function(x) {
    x %>%
      select(-applyto_chromgroups, -applyto_filtergroups) %>%
      mutate(region_filter_file = basename(region_filter_file),
             region_filter_threshold_file = basename(region_filter_threshold_file)) %>%
      ordered_columns()
  }
  list(individual = config$individual, bam = config$bam, chromgroup = config$chromgroup,
       chromosomes = config$chromosomes, reference = seqinfo(config$genome_ranges),
       vcf_rules = ordered_columns(config$vcf_rules), min_coverage = config$settings$min_germlineBAM_TotalReads,
       read_rules = rules(config$read_rules), genome_rules = rules(config$genome_rules))
}

prepare_filter_resources <- function(yaml.config, genome, config, directory) {
  if(!dir.create(directory, recursive = TRUE))
    stop("Cannot create new filter resource directory: ", directory, call. = FALSE)
  save_product <- function(name, object) qs_save(object, file.path(directory, paste0(name, ".qs2")))
  in_group <- function(mask) mask[seqnames(mask) %in% config$chromosomes]

  tracker <- config$genome_ranges
  genome_bases <- sum(width(GRanges(seqinfo(genome))))
  group_bases <- sum(width(tracker))
  stats <- tibble(
    filter = c("None (whole genome)", "chromgroup"),
    binsize = NA, threshold = NA, padding = NA, region_filter_threshold_file = NA,
    num_genomebases_individually_filtered = c(0L, genome_bases - group_bases),
    num_genomebases_remaining = c(genome_bases, group_bases)
  )

  # Each row counts this mask across the entire reference, then counts the
  # surviving bases in this chromgroup after all masks applied so far. Only
  # the lookup used for reads and calls is restricted to the chromgroup.
  apply_mask <- function(name, mask, row, ignore.strand = FALSE) {
    save_product(name, in_group(mask))
    tracker <<- GRanges_subtract(tracker, mask, ignore.strand = ignore.strand)
    row$num_genomebases_individually_filtered <- sum(width(mask))
    row$num_genomebases_remaining <- sum(width(tracker))
    stats <<- bind_rows(stats, row)
  }
  apply_mask("nbases", load_reference_summary(yaml.config, genome, "n_ranges")$n_ranges,
             tibble(filter = "Nbases"))

  bigwig <- cache_file(str_c(yaml.config$cache_dir, "/", config$bam, ".bw"), yaml.config)
  low_coverage <- load_germline_coverage_filter(
    yaml.config, config$individual, config$settings$min_germlineBAM_TotalReads, bigwig)
  seqlevels(low_coverage) <- seqlevels(config$genome_ranges)
  seqinfo(low_coverage) <- seqinfo(config$genome_ranges)
  apply_mask("coverage", low_coverage, tibble(filter = "min_germlineBAM_TotalReads"),
             ignore.strand = TRUE)
  rm(low_coverage)
  invisible(gc())

  variants <- filtered_germline_variants(yaml.config, config)
  save_product("variants", variants %>% filter(seqnames %in% config$chromosomes))
  # Preserve the original order and one column per observed VCF file, even
  # when that file has no matching variants on the selected chromosomes.
  sources <- variants %>% group_by(germline_vcf_file) %>% nest() %>% deframe()
  rm(variants)
  vcf_files <- basename(as.character(names(sources)))
  for(i in seq_along(sources)) {
    apply_mask(paste0("indel", i), germline_indel_mask(sources[[i]], config),
               tibble(filter = str_c(vcf_files[[i]], ":indelregion")))
  }
  rm(sources)
  invisible(gc())

  for(i in seq_len(nrow(config$read_rules))) {
    mask <- region_filter_mask(config$read_rules[i, ], config$genome_ranges)
    # Preserve Seqinfo for binnedAverage. Other chromosomes have constant
    # FALSE coverage and require no per-interval lookup data.
    save_product(paste0("reads", i), coverage(in_group(mask)) > 0)
    rm(mask)
    invisible(gc())
  }
  for(i in seq_len(nrow(config$genome_rules))) {
    rule <- config$genome_rules[i, ]
    row <- rule %>%
      rename(filter = region_filter_file) %>%
      mutate(filter = basename(filter), region_filter_threshold_file = basename(region_filter_threshold_file)) %>%
      select(-applyto_chromgroups, -applyto_filtergroups)
    apply_mask(paste0("genome", i), region_filter_mask(rule, config$genome_ranges), row)
    invisible(gc())
  }
  save_product("tracker", tracker)
  save_product("manifest", list(settings = filter_resource_settings(config),
                                vcf_files = vcf_files, stats = stats))
}

load_filter_resources <- function(directory, config) {
  # Load one mask at a time, deferring the large final tracker until output.
  read_product <- function(name, index = "") qs_read(file.path(directory, paste0(name, index, ".qs2")))
  manifest <- read_product("manifest")
  if(!identical(manifest$settings, filter_resource_settings(config)))
    stop("Prepared filter settings do not match this individual, chromgroup or filtergroup", call. = FALSE)

  stats <- manifest$stats
  if(nrow(config$genome_rules)) {
    rows <- which(!is.na(stats$region_filter_threshold_file))
    paths <- config$genome_rules$region_filter_threshold_file
    if(!identical(stats$region_filter_threshold_file[rows], basename(paths)))
      stop("Prepared genome filter order does not match the configuration", call. = FALSE)
    stats$region_filter_threshold_file[rows] <- paths
    # Tibble subassignment reorders attributes. Keep the original QS2 layout.
    attributes(stats) <- attributes(manifest$stats)
  }
  list(read = read_product, vcf_files = manifest$vcf_files, stats = stats)
}
