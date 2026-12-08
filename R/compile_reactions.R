#' Precompile the reactions
#'
#' By precompiling the reactions, you can run multiple SSA simulations repeatedly
#' without having to recompile the reactions every time.
#'
#' The propensity functions are compiled into a shared library. R can only load a limited number
#' of shared libraries (see [dyn.load()]), so they are handled with some care:
#'
#' * Reactions that were compiled recently are not compiled again: compiling the same reactions a
#'   second time, or passing them to [ssa()] without precompiling them, reuses the first result.
#'   The most recently used sets of reactions are remembered for this.
#' * A shared library is unloaded when it is no longer remembered and no compiled reactions and no
#'   simulation use it any more. R does this during garbage collection.
#'
#' With `hardcode_params = TRUE` the values of the parameters are part of the compiled code, and
#' every new set of values needs a shared library of its own.
#'
#' @param reactions '[reaction]' A list of multiple [reaction()] objects.
#' @param state_ids `[character]` The names of the states in the correct order.
#' @param params `[named numeric]` Constants that are used in the propensity functions.
#' @param buffer_ids `[character]` The order of any buffer calculations that are made as part of the propensity functions.
#' @param hardcode_params `[logical]` Whether or not to hardcode the values of `params` in the compilation of the propensity functions.
#'   Setting this to `TRUE` will result in a minor increase in performance. The values are then fixed when the reactions
#'   are compiled: passing other values of `params` to [ssa()] afterwards has no effect on these reactions.
#' @param fun_by `[integer]` Combine this number of propensity functions into one function.
#' @param debug `[logical]` Whether to print the resulting C++ code before compiling.
#'
#' @return A list of objects solely to be used by [ssa()].
#'
#' * `x[["state_change"]]`: A sparse matrix of reaction effects.
#' * `x[["reaction_ids"]]`: The names of the reactions.
#' * `x[["buffer_ids"]]`: A set of buffer variables found in the propensity functions.
#' * `x[["buffer_size"]]`: The minimum size of the buffer required.
#' * `x[["function_pointers"]]`: A list of compiled propensity functions.
#' * `x[["hardcode_params"]]`: Whether the parameters were hard coded into the source code.`
#'
#' @importFrom stringr str_count str_replace_all str_extract_all str_replace str_split
#' @importFrom Rcpp sourceCpp
#' @importFrom dynutils safe_tempdir %all_in%
#' @importFrom dplyr first
#' @importFrom readr write_lines
#' @importFrom Matrix sparseMatrix
#'
#' @examples
#' \donttest{
#' initial_state <- c(prey = 1000, predators = 1000)
#' params <- c(c1 = 10, c2 = 0.01, c3 = 10)
#' reactions <- list(
#'   #        propensity function     effects                       name for reaction
#'   reaction(~c1 * prey,             c(prey = +1),                 "prey_up"),
#'   reaction(~c2 * prey * predators, c(prey = -1, predators = +1), "predation"),
#'   reaction(~c3 * predators,        c(predators = -1),            "pred_down")
#' )
#'
#' compiled_reactions <- compile_reactions(
#'   reactions = reactions,
#'   state_ids = names(initial_state),
#'   params = params
#' )
#'
#' out <-
#'   ssa(
#'     initial_state = initial_state,
#'     reactions = compiled_reactions,
#'     params = params,
#'     method = ssa_exact(),
#'     final_time = 5,
#'     census_interval = .001,
#'     verbose = TRUE
#'   )
#'
#' plot_ssa(out)
#' }
#'
#' @export
compile_reactions <- function(
  reactions,
  state_ids,
  params,
  buffer_ids = NULL,
  hardcode_params = FALSE,
  fun_by = 10000L,
  debug = FALSE
) {
  assert_that(is.list(reactions))
  walk(seq_along(reactions), function(i) {
    assert_that(
      is(reactions[[i]], "SSA_reaction"),
      names(reactions[[i]]$effect) %all_in% state_ids
    )
  })
  reaction_ids <- map_chr(reactions, function(reac) reac$name) %|% paste0("reaction", seq_along(reactions))

  # check ids
  assert_that(
    is.character(state_ids),
    !any(duplicated(state_ids)),
    is.numeric(params),
    length(params) == 0 || !is.null(names(params)),
    !any(duplicated(buffer_ids)),
    is_scalar_logical(hardcode_params),
    is_scalar_integer(fun_by),
    !any(duplicated(reaction_ids))
  )

  # a name that starts with a digit cannot be told apart from a number in a propensity function
  numeric_ids <- grep("^[0-9]", c(state_ids, names(params), buffer_ids), value = TRUE)
  assert_that(
    length(numeric_ids) == 0,
    msg = paste0(
      "Names of states, parameters and buffers may not start with a digit: ",
      paste0("'", numeric_ids, "'", collapse = ", ")
    )
  )

  # create nu sparse matrix
  state_change_df <- map_df(seq_along(reactions), function(j) {
    reac <- reactions[[j]]

    data.frame(
      i = match(names(reac$effect), state_ids),
      j = j,
      x = reac$effect
    )
  })
  state_change <- Matrix::sparseMatrix(
    i = state_change_df$i,
    j = state_change_df$j,
    x = state_change_df$x
  )

  # add reaction ids assignments to propensity functions
  propensity_funs <- map_chr(reactions, "propensity")
  for (i in seq_along(propensity_funs)) {
    propensity_funs[[i]] <- gsub("(.*; *)?([^;]*)", paste0("\\1", reaction_ids[[i]], " = \\2"), propensity_funs[[i]])
  }

  # find the variables that the propensity functions assign a value to: an identifier
  # followed by a single `=`. The `=` in `==`, `<=`, `>=` and `!=` is not an assignment.
  variable_names <- propensity_funs %>%
    str_extract_all("[A-Za-z_][A-Za-z_0-9]* *=(?!=)") %>%
    map(function(x) str_replace_all(x, "[ =]", ""))

  buffer_usages <- map_int(variable_names, length) - 1
  if (is.null(buffer_ids)) {
    buffer_ids <- variable_names %>%
      unlist() %>%
      discard(~ . %in% reaction_ids) %>%
      unique()
  }
  buffer_size <- length(buffer_ids)

  # split propensity functions into words and non-words.
  # A letter inside a number (as in `1e-3`, `2.5E3` or `10L`) does not start a word.
  prop_split <-
    paste0(propensity_funs, ";", collapse = "") %>%
    str_replace_all("(?<![A-Za-z0-9_.])([A-Za-z_][A-Za-z0-9_]*)", " \\1 ") %>%
    str_split(" ") %>%
    first() %>%
    discard(~ . == "")

  # substitute state variables
  state_match <- match(prop_split, state_ids)
  state_ix <- which(!is.na(state_match))
  prop_split[state_ix] <- paste0("state[", state_match[state_ix] - 1, "]")

  # substitute parameters
  params_match <- match(prop_split, names(params))
  params_ix <- which(!is.na(params_match))
  if (hardcode_params) {
    prop_split[params_ix] <- paste0("CONST_", prop_split[params_ix])
  } else {
    prop_split[params_ix] <- paste0("params[", params_match[params_ix] - 1, "]")
  }

  # substitute buffer variables
  buffer_match <- match(prop_split, buffer_ids)
  buffer_ix <- which(!is.na(buffer_match))
  if (length(buffer_ix) > 0) {
    buffer_to_ix <- buffer_match[buffer_ix] - 1
    prop_split[buffer_ix] <- paste0("buffer[", buffer_to_ix, "]")
  }

  # substitute reaction ids
  reaction_match <- match(prop_split, reaction_ids)
  reaction_ix <- which(!is.na(reaction_match))
  prop_split[reaction_ix] <- paste0("propensity[", reaction_match[reaction_ix] - 1, "]")

  # get indices of semi colons
  prop_lines <-
    paste0(prop_split, collapse = " ") %>%
    str_replace_all(" *; *", ";") %>%
    str_split(";") %>%
    first() %>%
    discard(~ . == "")
  prop_lines <- paste0("  ", prop_lines, ";\n")
  forms_start <- seq(1, length(prop_lines), by = fun_by)
  forms_end <- pmin(forms_start + fun_by - 1, length(prop_lines))
  rcpp_function_code_blocks <-
    map_chr(seq_along(forms_start), function(i) {
      paste0(prop_lines[seq(forms_start[[i]], forms_end[[i]])], collapse = "")
    })

  # wrap into separate functions
  rcpp_codes <- paste0(
    "void calculate_propensity_", seq_along(rcpp_function_code_blocks) - 1, "(\n",
    "  const NumericVector& state,\n",
    "  const NumericVector& params,\n",
    "  const double time,\n",
    "  NumericVector& propensity,\n",
    "  NumericVector& buffer\n",
    ") {\n",
    rcpp_function_code_blocks,
    "}\n"
  )
  if (debug) {
    cat(rcpp_codes)
  }

  # compile code
  # TODO: only pass params which are needed
  function_pointers <- compile_propensity_functions(
    rcpp_codes,
    includes = if (hardcode_params) define_params(params) else character()
  )

  # return output
  l <- list(
    state_change = state_change,
    reaction_ids = reaction_ids,
    buffer_ids = buffer_ids,
    buffer_size = buffer_size,
    function_pointers = function_pointers,
    hardcode_params = hardcode_params
  )
  class(l) <- "SSA_reactions"
  l
}

# The propensity functions that were compiled most recently, by the hash of their source code.
# `entries` is ordered from least to most recently used.
propensity_function_cache <- new.env(parent = emptyenv())
propensity_function_cache$entries <- list()
propensity_function_cache$max_size <- 20L

propensity_function_cache_get <- function(key) {
  entry <- propensity_function_cache$entries[[key]]
  if (!is.null(entry)) {
    # move it to the end
    propensity_function_cache$entries[[key]] <- NULL
    propensity_function_cache$entries[[key]] <- entry
  }
  entry
}

propensity_function_cache_set <- function(key, entry) {
  entries <- propensity_function_cache$entries
  entries[[key]] <- entry

  # drop the least recently used ones
  num_too_many <- length(entries) - propensity_function_cache$max_size
  if (num_too_many > 0) {
    entries <- entries[-seq_len(num_too_many)]
  }

  propensity_function_cache$entries <- entries
  invisible(entry)
}

# An object that stands for a loaded shared library with propensity functions.
#
# Every pointer to a function of the library holds a reference to this object, so it is only
# garbage collected when nothing can call into the library any more: it was dropped from the
# cache, and no compiled reactions and no simulation that were created with it are left.
# Its finalizer then unloads the library.
#
# The cache hands out strong references only. A weak reference would allow a library to be found
# again after it was scheduled to be unloaded.
loaded_propensity_library <- function(path, dir) {
  handle <- new.env(parent = emptyenv())
  handle$path <- path
  handle$dir <- dir
  reg.finalizer(handle, unload_propensity_library, onexit = FALSE)
  handle
}

unload_propensity_library <- function(handle) {
  if (!is.null(handle$path)) {
    try(dyn.unload(handle$path), silent = TRUE)
  }
  # on Windows the library could not be removed while it was loaded
  unlink(handle$dir, recursive = TRUE, force = TRUE)
  invisible()
}

loaded_dll_paths <- function() {
  vapply(getLoadedDLLs(), function(dll) dll[["path"]], character(1), USE.NAMES = FALSE)
}

# Compile the propensity functions and return a list with a pointer to each of them.
#
# R can only load a limited number of shared libraries. This function therefore loads as few of
# them as it can: all functions are compiled into one library instead of one library each, source
# code that was compiled recently is not compiled again, and a library is unloaded when it is no
# longer in use (see loaded_propensity_library()).
compile_propensity_functions <- function(rcpp_codes, includes = character()) {
  function_names <- paste0("calculate_propensity_", seq_along(rcpp_codes) - 1)

  code <- paste0(
    "#include <Rcpp.h>\n",
    "using namespace Rcpp;\n",
    "\n",
    paste0(includes, collapse = ""),
    "\n",
    "typedef void (*TR_FUN)(const NumericVector&, const NumericVector&, const double, NumericVector&, NumericVector&);\n",
    "\n",
    paste0(rcpp_codes, collapse = "\n"),
    "\n",
    "static TR_FUN propensity_functions[] = {\n",
    paste0("  &", function_names, collapse = ",\n"),
    "\n};\n",
    "\n",
    "// The pointers have no finalizer: it would be code of this library, which could be unloaded\n",
    "// before the finalizer runs. Each pointer protects `library`, which keeps the library loaded.\n",
    "// [[Rcpp::export]]\n",
    "SEXP get_propensity_functions(SEXP library) {\n",
    "  List out(", length(rcpp_codes), ");\n",
    "  for (int i = 0; i < ", length(rcpp_codes), "; i++) {\n",
    "    out[i] = XPtr<TR_FUN>(&propensity_functions[i], false, R_NilValue, library);\n",
    "  }\n",
    "  return out;\n",
    "}\n"
  )

  key <- rlang::hash(code)
  cached <- propensity_function_cache_get(key)
  if (!is.null(cached)) {
    return(cached)
  }

  # create temporary dir for compilation
  tmpdir <- dynutils::safe_tempdir("gillespie")
  on.exit(unlink(tmpdir, recursive = TRUE, force = TRUE))

  loaded_before <- loaded_dll_paths()
  env <- new.env()
  Rcpp::sourceCpp(code = code, env = env, cacheDir = tmpdir)

  # the library that was just loaded. If it cannot be identified, it is never unloaded.
  path <- setdiff(loaded_dll_paths(), loaded_before)
  path <- path[grepl("^sourceCpp_", basename(path))]
  library_handle <- loaded_propensity_library(
    path = if (length(path) == 1) path else NULL,
    dir = tmpdir
  )

  function_pointers <- env$get_propensity_functions(library_handle)

  # the same attributes as the pointers that RcppXPtrUtils::cppXPtr() used to return
  for (i in seq_along(function_pointers)) {
    attributes(function_pointers[[i]]) <- list(
      class = "XPtr",
      type = "void",
      fname = function_names[[i]],
      args = c(
        "const NumericVector& state",
        "const NumericVector& params",
        "const double time",
        "NumericVector& propensity",
        "NumericVector& buffer"
      )
    )
  }

  propensity_function_cache_set(key, function_pointers)
}

# C++ macros that replace the parameters by their values, for `hardcode_params = TRUE`.
#
# The values are written as floating point literals with 17 significant digits. A whole number
# written as `1` would be an integer in C++, and `k / K` an integer division, and fewer digits
# would not give back the same double. The parentheses keep a negative value in one piece.
define_params <- function(params) {
  if (length(params) == 0) {
    return(character())
  }

  values <- as.numeric(params)
  literals <- sprintf("%.16e", values)
  literals[is.na(values)] <- "NA_REAL"
  literals[is.nan(values)] <- "R_NaN"
  literals[which(values == Inf)] <- "R_PosInf"
  literals[which(values == -Inf)] <- "R_NegInf"

  paste0("#define CONST_", names(params), " (", literals, ")\n", collapse = "")
}
