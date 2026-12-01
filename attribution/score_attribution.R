# Input is a complete shared vector of normalized log abundance values.
score_profiles <- function(matrix, members, reference) {
  stopifnot(is.matrix(matrix), is.logical(members), length(members) == nrow(matrix),
            length(reference) == nrow(matrix), all(is.finite(matrix)), all(is.finite(reference)))
  n <- nrow(matrix)
  k <- sum(members)
  stopifnot(k > 0, k < n)
  fixed <- sort(reference[!members])
  top <- max(1L, ceiling(.05 * n))
  max_auc <- min(top, k) * (top + 1 - (min(top, k) + 1) / 2)
  one_profile <- function(vec) {
    ordered <- rank(vec, ties.method = "average")
    selected <- ordered[members]
    weight <- selected^.25
    outside <- (n * (n + 1) / 2 - sum(selected)) / (n - k)
    integrated <- sum(selected * weight) / sum(weight) - outside
    low <- n + 1 - rank(vec, ties.method = "max")[members]
    high <- n + 1 - rank(vec, ties.method = "min")[members]
    end <- pmin(high, top)
    count <- pmax(0, end - low + 1)
    auc <- sum(count * (top + 1 - (low + end) / 2) / (high - low + 1)) / max_auc
    fixed_rank <- mean(vapply(vec[members], function(x)
      (sum(fixed < x) + sum(fixed <= x)) / (2 * length(fixed)), numeric(1))) - .5
    c(rank_score = integrated / n, equal_weight = mean(vec[members]),
      ssgsea_raw = integrated, singscore = (mean(selected) - (k + 1) / 2) / (n - k) - .5,
      aucell_top5 = auc, fixed_reference_percentile = fixed_rank)
  }
  vapply(seq_len(ncol(matrix)), function(j) one_profile(matrix[, j]), numeric(6))
}

decompose_score <- function(reference, exposed, members) {
  stopifnot(length(reference) == length(exposed))
  members_only <- ifelse(members, exposed, reference)
  background_only <- ifelse(members, reference, exposed)
  s <- score_profiles(cbind(reference, members_only, background_only, exposed), members, reference)
  m <- s[, 2] - s[, 1]
  b <- s[, 3] - s[, 1]
  total <- s[, 4] - s[, 1]
  interaction <- total - m - b
  cbind(member = m + interaction / 2, background = b + interaction / 2,
        interaction = interaction, total = total, member_only = m, background_only = b)
}
