# Purpose: Read task-effective adapter parameters inside sealed native R scripts
# Created: 2026-12-10
# Creator: Quasimodo
# Last modified: 2026-12-10

.glycornascout_effective_path <- function() {
  configured <- Sys.getenv("GLYCORNASCOUT_EFFECTIVE_CONFIG", unset = "")
  if (nzchar(configured)) {
    return(normalizePath(configured, mustWork = TRUE))
  }
  arguments <- commandArgs(trailingOnly = FALSE)
  file_argument <- arguments[grepl("^--file=", arguments)]
  start <- if (length(file_argument)) {
    normalizePath(sub("^--file=", "", file_argument[[1]]), mustWork = TRUE)
  } else {
    normalizePath(getwd(), mustWork = TRUE)
  }
  current <- if (dir.exists(start)) start else dirname(start)
  repeat {
    candidate <- file.path(current, "effective.json")
    if (file.exists(candidate)) {
      return(normalizePath(candidate, mustWork = TRUE))
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      break
    }
    current <- parent
  }
  stop("Task effective.json was not found", call. = FALSE)
}

.glycornascout_effective_document <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      if (!requireNamespace("jsonlite", quietly = TRUE)) {
        stop("The jsonlite package is required to read effective.json", call. = FALSE)
      }
      cached <<- jsonlite::fromJSON(
        .glycornascout_effective_path(),
        simplifyVector = FALSE
      )
    }
    cached
  }
})

.glycornascout_adapter_parameters <- function() {
  document <- .glycornascout_effective_document()
  values <- document[["adapter_parameters"]]
  if (is.null(values) || !is.list(values)) {
    stop("Task adapter parameters must be an object", call. = FALSE)
  }
  if (!length(values) || is.null(names(values)) || any(!nzchar(names(values)))) {
    stop("Task adapter parameter names must be nonempty strings", call. = FALSE)
  }
  valid <- vapply(
    values,
    function(value) length(value) == 1L && is.numeric(value) && is.finite(value),
    logical(1)
  )
  if (!all(valid)) {
    stop(
      paste0("Invalid adapter parameter: ", names(values)[which(!valid)][[1]]),
      call. = FALSE
    )
  }
  values
}

web_adapter_parameter <- function(name) {
  values <- .glycornascout_adapter_parameters()
  if (is.null(values[[name]])) {
    stop(paste0("Missing adapter parameter: ", name), call. = FALSE)
  }
  value <- values[[name]]
  if (length(value) != 1L || !is.numeric(value) || !is.finite(value)) {
    stop(paste0("Invalid adapter parameter: ", name), call. = FALSE)
  }
  value
}

web_adapter_number <- function(name) {
  as.numeric(web_adapter_parameter(name))
}

web_adapter_integer <- function(name) {
  value <- web_adapter_parameter(name)
  if (length(value) != 1L || is.na(value) || value != floor(value)) {
    stop(paste0("Adapter parameter must be an integer: ", name), call. = FALSE)
  }
  as.integer(value)
}

.glycornascout_replicate_mode <- function() {
  value <- .glycornascout_effective_document()[["replicate_mode"]]
  if (!is.character(value) || length(value) != 1L || !nzchar(value)) {
    stop("Task replicate mode is missing", call. = FALSE)
  }
  value
}
