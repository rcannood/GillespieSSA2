# R can only load a limited number of shared libraries. A library with compiled propensity
# functions is therefore unloaded when it is no longer remembered for reuse and no compiled
# reactions and no simulation use it any more.

dll_paths <- function() {
  vapply(getLoadedDLLs(), function(dll) dll[["path"]], character(1), USE.NAMES = FALSE)
}

# unloading happens during garbage collection. A simulation is only released by the first
# collection, and the library it used by the next one.
collect_garbage <- function() {
  for (i in 1:3) gc()
  invisible()
}

# remember only `size` sets of reactions while `code` runs
with_cache_size <- function(size, code) {
  old <- propensity_function_cache$max_size
  on.exit(propensity_function_cache$max_size <- old)
  propensity_function_cache$max_size <- size
  force(code)
}

# reactions that no other test compiles, different for every `offset`
compile_unique <- function(offset) {
  compile_reactions(
    reactions = list(reaction(paste0("unload_k * unload_x + ", offset), c(unload_x = +1))),
    state_ids = "unload_x",
    params = c(unload_k = 2)
  )
}
propensity_of <- function(compiled) {
  test_propensity_calculation(compiled, c(unload_k = 2), c(unload_x = 5), 0)$propensity
}

test_that("a library is unloaded when nothing uses it any more", {
  with_cache_size(1L, {
    before <- dll_paths()
    first <- compile_unique(101)
    first_path <- setdiff(dll_paths(), before)
    expect_length(first_path, 1)

    # compiling something else makes the cache forget the first one
    second <- compile_unique(102)
    collect_garbage()

    # it is still in use
    expect_true(first_path %in% dll_paths())
    expect_equal(propensity_of(first), 111)

    rm(first)
    collect_garbage()
    expect_false(first_path %in% dll_paths())

    # the other one is not affected
    expect_equal(propensity_of(second), 112)
  })
})

test_that("a simulation keeps the library it needs loaded", {
  with_cache_size(1L, {
    before <- dll_paths()
    compiled <- compile_unique(201)
    path <- setdiff(dll_paths(), before)

    sim <- ssa(
      initial_state = c(unload_x = 5),
      reactions = compiled,
      params = c(unload_k = 2),
      final_time = 1,
      method = ode_em(tau = .5, noise_strength = 0),
      return_simulator = TRUE
    )

    # the simulation is all that is left
    rm(compiled)
    other <- compile_unique(202)
    collect_garbage()
    expect_true(path %in% dll_paths())

    # also without the reference that the R object holds
    attr(sim, "prop_ptr") <- NULL
    collect_garbage()
    expect_true(path %in% dll_paths())

    sim$run()
    # dx/dt = 2 * x + 201 with steps of .5: 5 -> 110.5 -> 321.5
    expect_equal(as.numeric(sim$state), 321.5)

    rm(sim)
    collect_garbage()
    expect_false(path %in% dll_paths())
  })
})

test_that("compiling many different reactions does not keep their libraries loaded", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN

  with_cache_size(2L, {
    before <- dll_paths()
    for (i in 1:6) {
      compiled <- compile_unique(300 + i)
      expect_equal(propensity_of(compiled), 310 + i)
    }
    rm(compiled)
    collect_garbage()

    expect_lte(length(setdiff(dll_paths(), before)), 2)
  })
})

test_that("the reactions that were used least recently are forgotten first", {
  skip_on_cran() # compiles reactions, which is too slow for the time limit on CRAN

  with_cache_size(2L, {
    first <- compile_unique(401)
    second <- compile_unique(402)

    # use the first one again, then add a third: the second one has to go
    again <- compile_unique(401)
    third <- compile_unique(403)

    before <- dll_paths()
    again <- compile_unique(401)
    expect_length(setdiff(dll_paths(), before), 0)

    recompiled <- compile_unique(402)
    expect_length(setdiff(dll_paths(), before), 1)

    # the second one was compiled twice, and both work
    expect_equal(propensity_of(second), 412)
    expect_equal(propensity_of(recompiled), 412)
  })
})
