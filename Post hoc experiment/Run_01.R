# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Costs retain the supplied units; currency and price year were not specified.
# Duration-dependent progression utility is stored for later implementation.

tmz_inputs <- list(
  transitions = list(
    standard_tmz = c(stable_to_progressive = 0.0956,
                     stable_to_death = 0.0464,
                     progressive_to_death = 0.0861),
    long_term_tmz = c(stable_to_progressive = 0.0894,
                      stable_to_death = 0.0397,
                      progressive_to_death = 0.0689)
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(stable_months_1_to_3 = 1944,
                     stable_months_4_to_6 = 2453,
                     stable_subsequent_months = 350,
                     progressive = 2720,
                     death = 0),
    long_term_tmz = c(stable_months_1_to_3 = 1944,
                      stable_months_4_to_6 = 2453,
                      stable_subsequent_months = 2453,
                      progressive = 2720,
                      death = 0)
  ),
  design = list(cycle_length_months = 1, time_horizon_months = 60)
)

# Step 1: Store supplied inputs only. Sourcing this file produces no output.
# Costs retain the supplied units; currency and price year were not specified.
# Duration-dependent progression utility is stored for later implementation.

tmz_inputs <- list(
  transitions = list(
    standard_tmz = c(stable_to_progressive = 0.0956,
                     stable_to_death = 0.0464,
                     progressive_to_death = 0.0861),
    long_term_tmz = c(stable_to_progressive = 0.0894,
                      stable_to_death = 0.0397,
                      progressive_to_death = 0.0689)
  ),
  utilities = list(
    stable = 0.743,
    progressive = 0.731,
    decrement_per_consecutive_month_of_progression = 0.02
  ),
  costs = list(
    standard_tmz = c(stable_months_1_to_3 = 1944,
                     stable_months_4_to_6 = 2453,
                     stable_subsequent_months = 350,
                     progressive = 2720,
                     death = 0),
    long_term_tmz = c(stable_months_1_to_3 = 1944,
                      stable_months_4_to_6 = 2453,
                      stable_subsequent_months = 2453,
                      progressive = 2720,
                      death = 0)
  ),
  design = list(cycle_length_months = 1, time_horizon_months = 60)
)

# Step 2: Calculate state occupancy (proportions) for exactly 60 cycles.
# Assumptions: all patients initially stable; no progressive-to-stable return;
# death is absorbing. Transition probabilities are constant per monthly cycle.
# Cycle 1 is baseline: cycles 2:60 apply 59 monthly transitions in total.

states <- c("stable", "progressive", "death")
initial_distribution <- c(stable = 1, progressive = 0, death = 0)
n_cycles <- 60L

make_transition_matrix <- function(probabilities) {
  sp <- unname(probabilities["stable_to_progressive"])
  sd <- unname(probabilities["stable_to_death"])
  pd <- unname(probabilities["progressive_to_death"])
  # Rows = current state; columns = next state.
  transition_matrix <- matrix(
    c(1 - sp - sd, sp, sd,
      0, 1 - pd, pd,
      0, 0, 1),
    nrow = 3L, byrow = TRUE,
    dimnames = list(from = states, to = states)
  )
  stopifnot(all(is.finite(transition_matrix)),
            all(transition_matrix >= 0), all(transition_matrix <= 1),
            all(abs(rowSums(transition_matrix) - 1) < 1e-12))
  transition_matrix
}

calculate_trace <- function(transition_matrix) {
  stopifnot(identical(names(initial_distribution), states),
            all(is.finite(initial_distribution)),
            all(initial_distribution >= 0),
            abs(sum(initial_distribution) - 1) < 1e-12)
  occupancy <- matrix(0, nrow = n_cycles, ncol = length(states),
                      dimnames = list(NULL, states))
  occupancy[1L, ] <- initial_distribution
  for (cycle in 2L:n_cycles) {
    occupancy[cycle, ] <- occupancy[cycle - 1L, ] %*% transition_matrix
  }
  result <- data.frame(cycle = seq_len(n_cycles), occupancy,
                       row.names = NULL)
  stopifnot(nrow(result) == 60L,
            identical(result$cycle, 1L:60L),
            all(occupancy[1L, ] == initial_distribution),
            all(abs(rowSums(occupancy) - 1) < 1e-12),
            all(occupancy >= -1e-12), all(occupancy <= 1 + 1e-12),
            all(diff(occupancy[, "death"]) >= -1e-12))
  result
}

transition_matrices <- lapply(tmz_inputs$transitions, make_transition_matrix)
markov_traces <- lapply(transition_matrices, calculate_trace)
trace_standard_tmz <- markov_traces$standard_tmz
trace_long_term_tmz <- markov_traces$long_term_tmz

# Results remain stored without automatic printing.
# To inspect a trace, run: print(trace_standard_tmz)
# To export, optionally run:
# write.csv(trace_standard_tmz, "trace_standard_tmz.csv", row.names = FALSE)
# write.csv(trace_long_term_tmz, "trace_long_term_tmz.csv", row.names = FALSE)

# Step 3: Run after tmz_markov_trace.R in the same R session.
# Uses existing inputs and traces; no input data are redefined here.
# The requested decrement is interpreted as 0.02 utility units per month,
# not a subtraction of 0.02 annual QALYs from a monthly outcome.
# This is a model-cycle schedule, not time since individual progression:
# cycles 1-2: baseline progressive utility; cycles 3-25: 23 decrements;
# cycles 26-60: retain the cycle-25 utility for everyone in progression.
# Death utility is assumed zero. No discounting or half-cycle correction.
# All 60 rows, including the initial distribution at cycle 1, contribute.

stopifnot(exists("tmz_inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_qalms <- function(trace) {
  stopifnot(nrow(trace) == 60L, identical(trace$cycle, seq_len(60L)),
            all(c("stable", "progressive", "death") %in% names(trace)),
            all(is.finite(as.matrix(trace[, c("stable", "progressive", "death")]))),
            all(abs(rowSums(trace[, c("stable", "progressive", "death")]) - 1) < 1e-12))
  
  decrement_count <- pmin(pmax(trace$cycle - 2L, 0L), 23L)
  progressive_utility <- tmz_inputs$utilities$progressive -
    decrement_count *
    tmz_inputs$utilities$decrement_per_consecutive_month_of_progression
  
  result <- trace
  result$progressive_decrement_count <- decrement_count
  result$stable_utility <- tmz_inputs$utilities$stable
  result$progressive_utility <- progressive_utility
  result$death_utility <- 0
  result$stable_qalms <- result$stable * result$stable_utility *
    tmz_inputs$design$cycle_length_months
  result$progressive_qalms <- result$progressive * result$progressive_utility *
    tmz_inputs$design$cycle_length_months
  result$death_qalms <- result$death * result$death_utility *
    tmz_inputs$design$cycle_length_months
  result$cycle_qalms <- result$stable_qalms + result$progressive_qalms +
    result$death_qalms
  result$cumulative_qalms <- cumsum(result$cycle_qalms)
  
  # Check the decrement begins and stops at precisely the requested cycles.
  stopifnot(all(decrement_count[1:2] == 0L),
            identical(as.integer(decrement_count[3:25]), 1L:23L),
            all(decrement_count[25:60] == 23L),
            all(result$progressive_utility[25:60] ==
                  result$progressive_utility[25]))
  result
}

qalms_standard_tmz <- calculate_qalms(trace_standard_tmz)
qalms_long_term_tmz <- calculate_qalms(trace_long_term_tmz)

qalms_by_cycle <- rbind(
  data.frame(treatment = "Standard TMZ therapy", qalms_standard_tmz),
  data.frame(treatment = "Long-term TMZ therapy", qalms_long_term_tmz)
)
rownames(qalms_by_cycle) <- NULL

total_qalms <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_qalms = c(sum(qalms_standard_tmz$cycle_qalms),
                  sum(qalms_long_term_tmz$cycle_qalms))
)

# Display all cycles for both treatments, followed by their totals.
print(qalms_by_cycle, row.names = FALSE, max = nrow(qalms_by_cycle) *
        ncol(qalms_by_cycle))
print(total_qalms, row.names = FALSE)

total_qalys <- data.frame(
  treatment = total_qalms$treatment,
  total_qalys = total_qalms$total_qalms / 12
)

print(total_qalys, row.names = FALSE)

# Step 4: Run after tmz_markov_trace.R in the same R session.
# Reuses the existing inputs and traces without redefining data.
# Cycle 1 is the initial distribution; cycle 2 is month 1.
# Charge cycle 1 using the same unit costs as cycles 2-4.
# Stable cost schedule: cycles 1-4, 5-7, and 8-60.
# All 60 cycles contribute; no discounting or half-cycle correction.
# Costs are expected costs per initial patient in the supplied currency units.

stopifnot(exists("tmz_inputs"), exists("trace_standard_tmz"),
          exists("trace_long_term_tmz"))

calculate_cycle_costs <- function(trace, cost_inputs) {
  stopifnot(nrow(trace) == 60L,
            identical(trace$cycle, seq_len(60L)),
            all(c("stable", "progressive", "death") %in% names(trace)))
  occupancy <- as.matrix(trace[, c("stable", "progressive", "death")])
  stopifnot(all(is.finite(occupancy)), all(occupancy >= 0),
            all(abs(rowSums(occupancy) - 1) < 1e-12))
  
  result <- trace
  result$month <- result$cycle - 1L  # Month 0 denotes the initial row.
  result$stable_unit_cost <- ifelse(
    result$cycle <= 4L, cost_inputs[["stable_months_1_to_3"]],
    ifelse(result$cycle <= 7L, cost_inputs[["stable_months_4_to_6"]],
           cost_inputs[["stable_subsequent_months"]])
  )
  result$progressive_unit_cost <- cost_inputs[["progressive"]]
  result$death_unit_cost <- cost_inputs[["death"]]
  
  result$stable_cost <- result$stable * result$stable_unit_cost
  result$progressive_cost <- result$progressive * result$progressive_unit_cost
  result$death_cost <- result$death * result$death_unit_cost
  result$cycle_cost <- result$stable_cost + result$progressive_cost +
    result$death_cost
  result$cumulative_cost <- cumsum(result$cycle_cost)
  
  stopifnot(
    all(result$stable_unit_cost[1:4] == cost_inputs[["stable_months_1_to_3"]]),
    all(result$stable_unit_cost[5:7] == cost_inputs[["stable_months_4_to_6"]]),
    all(result$stable_unit_cost[8:60] == cost_inputs[["stable_subsequent_months"]])
  )
  result
}

costs_standard_tmz <- calculate_cycle_costs(
  trace_standard_tmz, tmz_inputs$costs$standard_tmz
)
costs_long_term_tmz <- calculate_cycle_costs(
  trace_long_term_tmz, tmz_inputs$costs$long_term_tmz
)

costs_by_cycle <- rbind(
  data.frame(treatment = "Standard TMZ therapy", costs_standard_tmz),
  data.frame(treatment = "Long-term TMZ therapy", costs_long_term_tmz)
)
rownames(costs_by_cycle) <- NULL

total_costs <- data.frame(
  treatment = c("Standard TMZ therapy", "Long-term TMZ therapy"),
  total_cost = c(sum(costs_standard_tmz$cycle_cost),
                 sum(costs_long_term_tmz$cycle_cost))
)

# Display every cycle for both treatments and the totals.
# Calculations retain full precision; rounding is for display only.
print(costs_by_cycle, row.names = FALSE,
      max = nrow(costs_by_cycle) * ncol(costs_by_cycle))
print(transform(total_costs, total_cost = round(total_cost, 2)),
      row.names = FALSE)

# Run after tmz_qalms.R and tmz_costs.R in the same R session.
# Comparison: Long-term TMZ therapy versus Standard TMZ therapy.
# Reuse full-precision totals; round only the displayed ICERs.

stopifnot(exists("total_costs"), exists("total_qalms"))

standard_cost_index <- match("Standard TMZ therapy", total_costs$treatment)
long_term_cost_index <- match("Long-term TMZ therapy", total_costs$treatment)
standard_qalm_index <- match("Standard TMZ therapy", total_qalms$treatment)
long_term_qalm_index <- match("Long-term TMZ therapy", total_qalms$treatment)
stopifnot(!anyNA(c(standard_cost_index, long_term_cost_index,
                   standard_qalm_index, long_term_qalm_index)))

incremental_cost <- total_costs$total_cost[long_term_cost_index] -
  total_costs$total_cost[standard_cost_index]
incremental_qalms <- total_qalms$total_qalms[long_term_qalm_index] -
  total_qalms$total_qalms[standard_qalm_index]
incremental_qalys <- incremental_qalms / 12

stopifnot(is.finite(incremental_cost), is.finite(incremental_qalms))
if (incremental_qalms == 0) {
  stop("ICERs are undefined because incremental effectiveness is zero.")
}

icer_per_qalm <- incremental_cost / incremental_qalms
icer_per_qaly <- incremental_cost / incremental_qalys

# Numeric results retain full precision for subsequent calculations.
icers <- data.frame(
  outcome = c("Cost per QALM gained", "Cost per QALY gained"),
  ICER = c(icer_per_qalm, icer_per_qaly)
)

# Character formatting guarantees no decimal places in the output.
icers_display <- data.frame(
  outcome = icers$outcome,
  ICER = sprintf("%.0f", icers$ICER)
)
cat("Long-term TMZ therapy versus Standard TMZ therapy\n")
print(icers_display, row.names = FALSE, right = FALSE)