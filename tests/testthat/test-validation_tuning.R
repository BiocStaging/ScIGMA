# Tuning of COMPASS (R/fct_validation.R and the chain scores written by the C++ code).

test_that("a COMPASS run writes the score of the best tree of each chain", {
    inputs <- synthetic_compass_inputs()
    prefix <- tempfile("compass_scores_")
    utils::capture.output(out <- suppressMessages(do.call(
        run_compass_mcmc,
        c(inputs, list(output_prefix = prefix, chains = 3L, chain_length = 30L, seed = 7L))
    )))
    expect_true(file.exists(out$chain_scores))
    scores <- validation_chain_scores(prefix)
    expect_identical(scores$chain, 0:2)
    expect_identical(sum(scores$selected), 1L)
    expect_identical(which(scores$selected), which.max(scores$log_score))
    expect_equal(scores$log_score, scores$log_likelihood + scores$log_prior, tolerance = 1e-8)
    expect_null(validation_chain_scores(tempfile("absent_")))
})

test_that("the agreement of two runs compares the singlets of both by genotype signature", {
    a <- matrix(c(0L, 0L, 1L, 0L, 1L, 1L, 0L, 0L), nrow = 2, dimnames = list(c("v1", "v2"), paste0("c", 1:4)))
    # Same partition (c1 and c4 together, c2 and c3 apart) with other genotypes for c2 and c3:
    # ARI 1; c2 (1, 0) -> (2, 1) changes 2 calls, c3 (1, 1) -> (1, 2) one, 3 of 8
    b <- a
    b[, "c2"] <- c(2L, 1L)
    b[, "c3"] <- c(1L, 2L)
    agreement <- validation_run_agreement(a, b)
    expect_identical(agreement$n_cells, 4L)
    expect_equal(agreement$ari, 1)
    expect_equal(agreement$changed_calls, 3 / 8)
    # A doublet in one run leaves the cell out
    b[, "c4"] <- NA_integer_
    expect_identical(validation_run_agreement(a, b)$n_cells, 3L)
    expect_equal(validation_run_agreement(a, a)$changed_calls, 0)
})

test_that("the choice is the cheapest configuration of the plateau", {
    summary <- data.frame(
        chains = c(1, 1, 2, 4, 8),
        chain_length = c(100, 800, 400, 800, 800),
        accuracy_mean = c(0.80, 0.896, 0.899, 0.900, 0.901),
        ari_median = c(0.90, 0.995, 0.999, 1, 1),
        changed_calls_mean = c(0.05, 0.004, 0.001, 0, 0),
        score_mean = c(-1100, -1000.05, -1000.02, -1000.00, -1000.00)
    )
    result <- validation_tuning_choice(summary)
    # costs 100, 800, 800, 3200, 6400; 1 x 100 is unstable; 1 x 800 and 2 x 400 cost 800 each:
    # both are on the plateau (accuracy >= 0.896, score >= -1000.1), the fewer chains win
    expect_identical(result$table$on_plateau, c(FALSE, TRUE, TRUE, TRUE, TRUE))
    expect_identical(c(result$choice$chains, result$choice$chain_length), c(1, 800))
    # A stricter accuracy tolerance moves the choice
    stricter <- validation_tuning_choice(summary, accuracy_tolerance = 0.003)
    expect_identical(c(stricter$choice$chains, stricter$choice$chain_length), c(2, 400))
    # Nothing qualifies: no choice
    expect_null(validation_tuning_choice(summary, min_ari = 1.01)$choice)
})

test_that("the cost of the choice can be a measured time, under a memory limit", {
    summary <- data.frame(
        chains = c(1, 1, 2, 4, 8),
        chain_length = c(100, 800, 400, 800, 800),
        accuracy_mean = c(0.80, 0.896, 0.899, 0.900, 0.901),
        ari_median = c(0.90, 0.995, 0.999, 1, 1),
        changed_calls_mean = c(0.05, 0.004, 0.001, 0, 0),
        score_mean = c(-1100, -1000.05, -1000.02, -1000.00, -1000.00),
        cpu_s_median = c(1, 9, 8, 30, 60),
        peak_rss_mb_max = c(900, 1000, 1200, 1500, 2100)
    )
    # On the plateau (rows 2-5), 2 x 400 has the shortest time
    by_time <- validation_tuning_choice(summary, cost = "cpu_s_median")
    expect_identical(c(by_time$choice$chains, by_time$choice$chain_length), c(2, 400))
    expect_identical(by_time$table$chain_steps, c(100, 800, 800, 3200, 6400))
    expect_identical(by_time$table$cost, summary$cpu_s_median)
    # A memory limit of 1,100 MB leaves 1 x 800 only
    limited <- validation_tuning_choice(summary, cost = "cpu_s_median", max_memory_mb = 1100)
    expect_identical(limited$table$within_memory, c(TRUE, TRUE, FALSE, FALSE, FALSE))
    expect_identical(c(limited$choice$chains, limited$choice$chain_length), c(1, 800))
    # Equal times: the smaller memory wins, before the fewer chains
    tied <- summary
    tied$cpu_s_median[3] <- 9
    tied$peak_rss_mb_max[2] <- 1300
    tied_choice <- validation_tuning_choice(tied, cost = "cpu_s_median")$choice
    expect_identical(c(tied_choice$chains, tied_choice$chain_length), c(2, 400))
    expect_error(validation_tuning_choice(summary, cost = "absent"), "absent")
    # A limit on the chance that every chain misses the best score: 2 x 400 (0.2) is out
    summary$all_chains_miss_upper <- c(0.9, 0.05, 0.2, 0.001, 0)
    reliable <- validation_tuning_choice(summary, cost = "cpu_s_median", max_miss = 0.1)
    expect_identical(reliable$table$reliable, c(FALSE, TRUE, FALSE, TRUE, TRUE))
    expect_identical(c(reliable$choice$chains, reliable$choice$chain_length), c(1, 800))
    expect_identical(validation_tuning_choice(summary, cost = "cpu_s_median")$table$reliable, rep(TRUE, 5))
    # The score left out: a configuration far below the best score can be chosen
    far <- summary
    far$score_mean[3] <- -1500
    expect_false(validation_tuning_choice(far, cost = "cpu_s_median")$table$best_scoring[3])
    no_score <- validation_tuning_choice(far, cost = "cpu_s_median", score_relative_tolerance = NULL)
    expect_identical(no_score$table$best_scoring, rep(TRUE, 5))
    expect_identical(c(no_score$choice$chains, no_score$choice$chain_length), c(2, 400))
})

test_that("the output of the time utility gives the peak memory and the times of the process", {
    macos <- c(
        "real 12,50", "user 11,20", "sys 0,80",
        "          1310720000  maximum resident set size",
        "                   0  average shared memory size",
        "           934104000  peak memory footprint"
    )
    parsed <- validation_parse_time_output(macos)
    expect_equal(parsed$process_elapsed_s, 12.5)
    expect_equal(parsed$process_cpu_s, 12)
    expect_equal(parsed$peak_rss_mb, 1310720000 / 2^20)
    expect_equal(parsed$peak_footprint_mb, 934104000 / 2^20)
    gnu <- c(
        "\tCommand being timed: \"Rscript x.R\"",
        "\tUser time (seconds): 95.10",
        "\tSystem time (seconds): 1.90",
        "\tElapsed (wall clock) time (h:mm:ss or m:ss): 1:02:03.50",
        "\tMaximum resident set size (kbytes): 1536000"
    )
    parsed <- validation_parse_time_output(gnu)
    expect_equal(parsed$process_elapsed_s, 3723.5)
    expect_equal(parsed$process_cpu_s, 97)
    expect_equal(parsed$peak_rss_mb, 1500)
    expect_true(is.na(parsed$peak_footprint_mb))
    expect_equal(validation_parse_time_output(c("\tElapsed (wall clock) time (h:mm:ss or m:ss): 2:03.25",
                                                "\tMaximum resident set size (kbytes): 1024"))$process_elapsed_s, 123.25)
    unknown <- validation_parse_time_output("nothing here")
    expect_true(all(is.na(unlist(unknown))))
})

# Chains of two lengths, seeds 1-2, chains 0-1; the runs of 1 and 2 chains of a seed share
# chain 0 (seed_seq{seed, chain}). Best score -100, tolerance 1e-4 x 100 = 0.01.
#   length 100: (1, 0) -100, (1, 1) -105, (2, 0) -100.005, (2, 1) -120 -> 2 of 4 reached
#   length 200: every chain at -100 -> 4 of 4
convergence_scores <- function() {
    two_chains <- data.frame(
        chain_length = rep(c(100L, 200L), each = 4L),
        seed = rep(c(1L, 1L, 2L, 2L), 2L),
        chain = rep(0:1, 4L),
        log_score = c(-100, -105, -100.005, -120, rep(-100, 4L))
    )
    one_chain <- two_chains[two_chains$chain == 0L, ]
    rbind(cbind(chains = 2L, two_chains), cbind(chains = 1L, one_chain))
}

test_that("the convergence of the chains counts each chain once and gives the chance that every chain misses", {
    convergence <- validation_chain_convergence(convergence_scores(), chain_counts = c(1L, 2L, 4L))
    expect_identical(convergence$chain_length, c(100L, 200L))
    expect_identical(convergence$n_chains, c(4L, 4L))
    expect_identical(convergence$n_reached, c(2L, 4L))
    expect_equal(convergence$p_reached, c(0.5, 1))
    expect_equal(convergence$miss_1, c(0.5, 0))
    expect_equal(convergence$miss_2, c(0.25, 0))
    expect_equal(convergence$miss_4, c(0.0625, 0))
    # Clopper-Pearson: 4 of 4 -> lower bound 0.025^(1/4); the upper chance of a miss uses it
    expect_equal(convergence$p_lower[2], 0.025^(1 / 4))
    expect_equal(convergence$p_upper[2], 1)
    expect_equal(convergence$miss_upper_2[2], (1 - 0.025^(1 / 4))^2)
    expect_true(convergence$p_lower[1] < 0.5 && convergence$p_upper[1] > 0.5)
    # A wider tolerance: -100.005 and -105 both within 1e-1 x 100 = 10, -120 not
    wide <- validation_chain_convergence(convergence_scores(), chain_counts = 1L, relative_tolerance = 0.1)
    expect_identical(wide$n_reached, c(3L, 4L))
})

test_that("a chain that differs between runs of the same seed stops the convergence", {
    scores <- convergence_scores()
    scores$log_score[scores$chains == 1L & scores$chain_length == 100L & scores$seed == 1L] <- -101
    expect_error(validation_chain_convergence(scores, chain_counts = 1L), "differs between runs")
})
