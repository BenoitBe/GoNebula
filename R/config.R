# Configuration: defaults, loading and validation ------------------------------

GONEBULA_DEFAULTS <- list(
  project        = "GoNebula",
  output_dir     = "gonebula_results",
  id_strip_regex = NULL,
  annotation     = list(gene2go = NULL, labels = NULL),
  group_label    = "group",          # how groups are called in outputs (tissue, cell line...)
  lists          = NULL,              # default list definitions shared by all groups
  analysis = list(
    ontologies     = c("BP", "MF", "CC"),
    min_gs_size    = 10,
    max_gs_size    = 500,
    p_adjust       = "BH",
    fdr_cutoff     = 0.05,
    min_list_genes = 10,
    directions     = c("Up", "Down", "All")
  ),
  reduction = list(enabled = TRUE, measure = "Rel", threshold = 0.7),
  topgo     = list(enabled = FALSE, algorithm = "weight01", statistic = "fisher",
                   node_size = 10, p_cutoff = 0.05, min_sig = 2),
  plots     = list(enabled = TRUE, top_n = 8, formats = c("png", "pdf"), dpi = 300,
                   label_width = 55),
  compare   = list(enabled = TRUE, min_groups = 2, max_terms = 40)
)

load_config <- function(path) {
  if (!file.exists(path)) stop("Config file not found: ", path, call. = FALSE)
  user <- yaml::read_yaml(path)
  # nested maps are merged with the defaults; group and list definitions are taken as is
  cfg <- utils::modifyList(GONEBULA_DEFAULTS, user[setdiff(names(user), c("groups", "lists"))])
  cfg$groups <- user$groups
  cfg$lists <- user$lists
  cfg$base_dir <- normalizePath(dirname(path))
  cfg$config_file <- normalizePath(path)

  # groups: accept a list of maps (with name) or a named map
  g <- cfg$groups
  if (length(g) == 0) stop("Config: 'groups' is empty", call. = FALSE)
  if (!is.null(names(g)) && all(nzchar(names(g))))
    g <- lapply(names(g), function(n) c(list(name = n), g[[n]]))
  for (i in seq_along(g)) {
    if (is.null(g[[i]]$name)) stop("Config: group ", i, " has no 'name'", call. = FALSE)
    if (is.null(g[[i]]$background)) stop("Config: group '", g[[i]]$name, "' has no 'background'", call. = FALSE)
    g[[i]]$lists <- g[[i]]$lists %||% cfg$lists
    if (is.null(g[[i]]$lists)) stop("Config: no 'lists' for group '", g[[i]]$name, "'", call. = FALSE)
  }
  cfg$groups <- stats::setNames(g, vapply(g, `[[`, "", "name"))
  if (anyDuplicated(names(cfg$groups))) stop("Config: duplicated group names", call. = FALSE)

  a <- cfg$analysis
  if (is.null(cfg$annotation$gene2go)) stop("Config: annotation$gene2go is required", call. = FALSE)
  if (!all(a$ontologies %in% c("BP", "MF", "CC"))) stop("Config: ontologies must be BP, MF, CC", call. = FALSE)
  if (!all(a$directions %in% c("Up", "Down", "All"))) stop("Config: directions must be Up, Down, All", call. = FALSE)
  if (!a$p_adjust %in% stats::p.adjust.methods) stop("Config: unknown p_adjust method", call. = FALSE)
  if (!cfg$reduction$measure %in% c("Resnik", "Lin", "Rel", "Jiang", "Wang"))
    stop("Config: reduction$measure must be Resnik, Lin, Rel, Jiang or Wang", call. = FALSE)
  out <- cfg$output_dir
  if (!grepl("^(/|[A-Za-z]:)", out)) out <- file.path(cfg$base_dir, out)
  cfg$output_dir <- out
  cfg
}
