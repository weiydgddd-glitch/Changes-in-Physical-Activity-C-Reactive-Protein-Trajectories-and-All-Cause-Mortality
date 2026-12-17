# Physical activity transitions, CRP trajectories and all-cause mortality in HRS
# Rscript analysis.R data results [workers]
library(survival)
library(nnet)

baseline <- c("age", "sex", "race", "education", "married", "employed",
              "smoking", "drinking", "bmi", "multimorbidity")
updated <- baseline[5:10]
conditions <- c("hibpe", "diabe", "cancre", "lunge", "hearte", "stroke", "psyche", "arthre")
end_date <- as.Date("2022-12-31")

read_hrs <- function(path) {
  read_file <- function(folder, name, fields) {
    file <- file.path(path, folder, name)
    if (!file.exists(file)) file <- file.path(path, name)
    x <- haven::read_dta(file, col_select = tidyselect::all_of(fields))
    as.data.frame(lapply(x, as.numeric))
  }
  wave_fields <- function(w, suffix) as.vector(outer(paste0("r", w), suffix, paste0))
  fields <- c("hhidpn", "ragender", "raracem", "rahispan", "raddate", "radyear", "radmonth",
              wave_fields(7:9, c("vgactx", "mdactx", "agey_b", "wtresp")),
              wave_fields(c(7:9, 13:15), c("mstat", "lbrf", "smokev", "smoken", "drink",
                                          "bmi", conditions)),
              "r13iwbeg", wave_fields(13:16, c("iwend", "iwstat")))
  rand <- read_file("randhrs1992_2022v1_STATA", "randhrs1992_2022v1.dta", fields)
  edu <- read_file("HarmonizedHRSvC_STATA", "H_HRS_c.dta", c("hhidpn", "raeducl"))
  crp <- read_file("DBS_CRP", "HRS_CRP_XWAVE.dta",
                   c("HHID", "PN", paste0(LETTERS[11:16], "XCRP_ADJ")))
  crp$hhidpn <- crp$HHID * 1000 + crp$PN
  stopifnot(!anyDuplicated(rand$hhidpn), !anyDuplicated(edu$hhidpn), !anyDuplicated(crp$hhidpn))
  rand$education <- edu$raeducl[match(rand$hhidpn, edu$hhidpn)]
  cbind(rand, crp[match(rand$hhidpn, crp$hhidpn), 3:8])
}

activity <- function(v, m, strict = FALSE) {
  valid <- v %in% 1:5 & m %in% 1:5
  active <- if (strict) {
    v == 1 | m == 1 | (v == 2 & m <= 4) | (v == 3 & m <= 2)
  } else {
    v <= 2 | m <= 2 | (v == 3 & m == 3)
  }
  ifelse(valid, as.integer(active), NA_integer_)
}

crp_group <- function(x) {
  pattern <- apply(ifelse(x >= 3, "H", "L"), 1, paste0, collapse = "")
  groups <- if (ncol(x) == 3) {
    c(LLL = 1, HLL = 2, HHL = 2, HLH = 3, LHL = 3, LLH = 4, LHH = 4, HHH = 5)
  } else {
    c(LL = 1, HL = 2, LH = 4, HH = 5)
  }
  labels <- c("Stably low", "Decreasing", "Fluctuating", "Increasing", "Stably high")
  factor(groups[pattern], levels = unique(unname(groups)), labels = labels[unique(unname(groups))])
}

rand_date <- function(x) as.Date(x, origin = "1960-01-01")
month_end <- function(x) {
  first <- as.Date(format(x, "%Y-%m-01"))
  as.Date(format(first + 32, "%Y-%m-01")) - 1
}

# RAND stores interview months at their midpoint. Use only dated contacts for
# the last observed month and examine undated wave 16 vital status separately.
follow_up <- function(r) {
  start <- rand_date(r$r13iwbeg)
  contact <- lapply(13:16, function(w) month_end(rand_date(r[[paste0("r", w, "iwend")]])))
  last <- do.call(pmax, c(contact, list(na.rm = TRUE)))
  death <- rand_date(r$raddate)
  known <- !is.na(r$radyear) & r$radmonth %in% 1:12
  death[known] <- month_end(as.Date(sprintf("%04d-%02d-01", r$radyear[known], r$radmonth[known])))
  died <- Reduce("|", lapply(13:16, function(w) r[[paste0("r", w, "iwstat")]] %in% c(2, 3, 5, 6)))
  event <- !is.na(death) & death <= end_date
  complete <- !is.na(contact[[4]]) | (!is.na(death) & death > end_date)
  exit <- pmin(last, end_date)
  exit[complete] <- end_date
  exit[event] <- death[event]
  alive16 <- r$r16iwstat %in% 4 & !event
  alt <- exit
  alt[alive16] <- end_date
  days <- function(x) as.numeric(x - start)
  data.frame(start, death, exit, event = as.integer(event), days = days(exit),
             status_days = days(alt), lost = !event & exit < end_date,
             undated = (died | !is.na(r$radyear)) & is.na(death),
             t13 = days(contact[[1]]), t14 = days(contact[[2]]), t15 = days(contact[[3]]))
}

health <- function(r, wave) {
  getv <- function(s) {
    if (length(wave) == 1L) return(r[[paste0("r", wave, s)]])
    ifelse(r$A, r[[paste0("r", wave[1], s)]], r[[paste0("r", wave[2], s)]])
  }
  ever <- getv("smokev")
  now <- getv("smoken")
  smoke <- ifelse(now == 1, 3, ifelse(ever == 1, 2, 1))
  smoke[!is.na(ever) & ever == 0 & is.na(now)] <- 1
  chronic <- rowSums(sapply(conditions, getv))
  marital <- getv("mstat")
  data.frame(married = factor(ifelse(is.na(marital), NA, marital %in% 1:3), c(FALSE, TRUE)),
             employed = factor(getv("lbrf") == 1, c(FALSE, TRUE)),
             smoking = factor(smoke, 1:3, c("Never", "Former", "Current")),
             drinking = factor(getv("drink"), 0:1, c("Never", "Ever")),
             bmi = getv("bmi"),
             multimorbidity = factor(chronic >= 2, c(FALSE, TRUE)))
}

cohort <- function(r) {
  flow <- data.frame()
  keep <- function(label, ok) {
    ok <- !is.na(ok) & ok
    flow <<- rbind(flow, data.frame(step = label, excluded = sum(!ok), n = sum(ok),
                                  A = sum(ok & r$A), B = sum(ok & !r$A)))
    r <<- r[ok, , drop = FALSE]
  }
  cols <- paste0(LETTERS[11:16], "XCRP_ADJ")
  r$A <- !is.na(r$KXCRP_ADJ)
  r <- r[r$A | !is.na(r$LXCRP_ADJ), ]
  keep("First CRP in 2006 or 2008", rep(TRUE, nrow(r)))
  keep("At least three CRP measurements", rowSums(!is.na(r[cols])) >= 3)
  v <- function(i, s) ifelse(r$A, r[[paste0("r", i, s)]], r[[paste0("r", i + 1, s)]])
  for (i in 1:2) {
    r[[paste0("pa", i)]] <- activity(v(6 + i, "vgactx"), v(6 + i, "mdactx"))
    r[[paste0("alt", i)]] <- activity(v(6 + i, "vgactx"), v(6 + i, "mdactx"), TRUE)
  }
  keep("Both activity assessments", complete.cases(r[c("pa1", "pa2")]))
  r$age <- v(7, "agey_b")
  keep("Age 51 or older at first assessment", r$age >= 51)
  r <- cbind(r, follow_up(r))
  keep("No recorded death before 2016", is.na(r$death) | r$death >= as.Date("2016-01-01"))
  keep("Wave 13 interview with a start date", !is.na(r$start))
  keep("No death with unresolved timing", !r$undated)
  keep("Positive follow-up", r$days > 0)
  r$sw <- v(8, "wtresp")
  keep("Positive respondent weight at second assessment", is.finite(r$sw) & r$sw > 0)

  crp <- t(apply(r[cols], 1, function(z) unname(z[!is.na(z)][1:3])))
  colnames(crp) <- paste0("crp", 1:3)
  race <- ifelse(r$rahispan == 1, 3, ifelse(r$raracem == 1, 1, ifelse(r$raracem == 2, 2, 4)))
  base <- data.frame(age = r$age, sex = factor(r$ragender, 1:2, c("Male", "Female")),
                     race = factor(race, 1:4, c("NH White", "NH Black", "Hispanic", "Other")),
                     education = factor(r$education, 1:3, c("Lower", "Upper", "Tertiary")),
                     health(r, 7:8))
  second <- health(r, 8:9)
  names(second) <- paste0(updated, "2")
  x <- data.frame(base, second, cohort = factor(ifelse(r$A, "A", "B")),
                  r[c("pa1", "pa2", "event", "lost")], trajectory = crp_group(crp),
                  log_sw = log(r$sw))
  km <- survfit(Surv(days, event) ~ 1, data = r)
  x$cumhaz <- km$cumhaz[match(r$days, km$time)]
  aux <- data.frame(r[c("alt1", "alt2", "days", "status_days", "sw", "t13", "t14", "t15")],
                    crp, later = crp_group(crp[, 2:3]))
  # Lagged health measurements used only for the censoring models.
  for (j in 13:15) aux[paste0(updated, j)] <- health(r, j)
  stopifnot(!anyNA(aux[c("days", "status_days", "later")]), all(r$event + r$lost <= 1),
            !anyNA(x[c("trajectory", "cumhaz", "event", "lost")]))
  list(x = x, aux = aux, flow = flow,
       endpoints = data.frame(n = nrow(r), deaths = sum(r$event), lost = sum(r$lost),
                              administrative = sum(!r$lost & !r$event),
                              undated_alive16 = sum(r$status_days > r$days),
                              rand_death_date_fallback = sum(r$event & is.na(r$radmonth))))
}

impute <- function(z, m, iterations) {
  imp <- mice::mice(z$x, method = "cart", m = m, maxit = iterations,
                    seed = 1005, printFlag = FALSE)
  sets <- lapply(seq_len(m), function(i) {
    d <- cbind(mice::complete(imp, i), z$aux)
    stopifnot(!anyNA(d[c(baseline, paste0(updated, "2"))]))
    # Retain the most recent recorded value if a follow-up item is unavailable.
    for (s in updated) {
      last <- d[[paste0(s, "2")]]
      for (j in 13:15) {
        name <- paste0(s, j)
        obs <- !is.na(d[[name]])
        last[obs] <- d[[name]][obs]
        d[[name]] <- last
      }
    }
    d
  })
  attr(sets, "events") <- imp$loggedEvents
  sets
}

# Stabilized treatment weights. The first wave contributes a factor of one.
observed_prob <- function(model, y) {
  if (!model$converged) stop("Treatment model did not converge")
  p <- fitted(model)
  ifelse(y == 1, p, 1 - p)
}

truncate_weight <- function(w) {
  stopifnot(all(is.finite(w)), all(w > 0))
  q <- quantile(w, c(.01, .99), names = FALSE)
  pmin(pmax(w, q[1]), q[2])
}

treatment <- function(d, strict = FALSE) {
  if (strict) {
    d$pa1 <- d$alt1
    d$pa2 <- d$alt2
  }
  d$activity <- factor(2 - d$pa1 - d$pa2, 0:2, c("Both", "One", "Neither"))
  d$transition <- factor(10 * d$pa1 + d$pa2, c(11, 10, 1, 0),
                         c("Active to active", "Active to inactive",
                           "Inactive to active", "Inactive to inactive"))
  predictors <- c("pa1", baseline)
  num <- glm(reformulate(predictors, "pa2"), family = binomial(), data = d)
  den <- glm(reformulate(c(predictors, paste0(updated, "2")), "pa2"),
             family = binomial(), data = d)
  d$p_num <- observed_prob(num, d$pa2)
  d$p_den <- observed_prob(den, d$pa2)
  d$iptw_raw <- d$p_num / d$p_den
  d$iptw <- truncate_weight(d$iptw_raw)
  d$product <- d$iptw * d$sw
  d$weight <- truncate_weight(d$product)
  d$weight <- d$weight / mean(d$weight)
  d
}

# Each dated interview creates a retention decision for the next wave.
# Death ends observation as an event. A loss ends observation at that contact.
censoring <- function(d) {
  d$id <- seq_len(nrow(d))
  d$begin <- 0
  d$ipcw <- 1
  intervals <- counts <- list()
  for (j in 13:15) {
    t <- d[[paste0("t", j)]]
    at <- which(!is.na(t) & t > d$begin & (t < d$days | (t == d$days & d$lost)))
    a <- d[at, ]
    a$retained <- as.integer(!a$lost | a$days > t[at])
    counts[[j - 12]] <- data.frame(wave = 1992 + 2 * j, eligible = nrow(a),
                                   losses = sum(!a$retained))
    ratio <- rep(1, nrow(a))
    if (any(!a$retained)) {
      vars <- c(baseline, "activity", paste0(updated, "2"), paste0(updated, j))
      num <- glm(reformulate(baseline, "retained"), family = binomial(), data = a)
      den <- glm(reformulate(vars, "retained"), family = binomial(), data = a)
      if (!num$converged || !den$converged) stop("Retention model did not converge")
      ratio <- fitted(num) / fitted(den)
    }
    stay <- at[a$retained == 1]
    part <- d[stay, ]
    part$days <- t[stay]
    part$event <- 0L
    intervals[[j - 12]] <- part
    d$begin[stay] <- t[stay]
    d$ipcw[stay] <- d$ipcw[stay] * ratio[a$retained == 1]
  }
  long <- do.call(rbind, c(intervals, list(d)))
  long$analysis_weight <- long$weight * long$ipcw
  counts <- do.call(rbind, counts)
  stopifnot(all(long$days > long$begin), sum(long$event) == sum(d$event),
            sum(counts$losses) == sum(d$lost), all(is.finite(long$analysis_weight)),
            all(long$analysis_weight > 0), sum(long$days - long$begin) == sum(d$days))
  list(data = long, counts = counts)
}

# The G-formula averages fitted relative hazards over the empirical covariate
# distribution. Trajectory terms are components of the sum, not separate NIEs.
gformula <- function(d, exposure = "activity", mediator = "trajectory", long = NULL, med = NULL) {
  d$A <- d[[exposure]]
  d$M <- d[[mediator]]
  d$age <- (d$age - 65) / 10
  d$bmi <- (d$bmi - 25) / 10
  if (is.null(med)) med <- multinom(reformulate(c("A", baseline), "M"), data = d,
                  weights = weight, trace = FALSE, maxit = 500, reltol = 1e-10)
  if (med$convergence != 0 || nrow(coef(med)) != nlevels(d$M) - 1)
    stop("Mediator model did not converge or a trajectory was absent")
  terms <- c("A", "M", baseline)
  if (is.null(long)) {
    fit <- coxph(reformulate(terms, "Surv(days, event)"), data = d,
                 weights = weight, ties = "efron", robust = FALSE)
  } else {
    intervals <- d[long$id, ]
    intervals[c("begin", "days", "event", "analysis_weight")] <-
      long[c("begin", "days", "event", "analysis_weight")]
    fit <- coxph(reformulate(terms, "Surv(begin, days, event)"), data = intervals,
                 weights = analysis_weight, ties = "efron", robust = FALSE)
  }
  if (anyNA(coef(fit))) stop("Non-estimable outcome coefficient")
  # Both models have main effects only. Evaluate all exposure and CRP
  # combinations by shifting the reference prediction on the linear scale.
  pa <- levels(d$A)
  tr <- levels(d$M)
  ref <- d
  ref$A[] <- pa[1]
  ref$M[] <- tr[1]
  p0 <- predict(med, ref, type = "probs")[, tr, drop = FALSE]
  r0 <- predict(fit, ref, type = "risk", reference = "sample")
  hr_m <- c(1, exp(coef(fit)[paste0("M", tr[-1])]))
  ref_terms <- colMeans(p0 * r0) * hr_m
  result <- lapply(pa[-1], function(a) {
    name <- paste0("A", a)
    p <- sweep(p0, 2, c(1, exp(coef(med)[tr[-1], name])), "*")
    p <- p / rowSums(p)
    terms_a <- colMeans(p * r0) * hr_m
    nde <- unname(coef(fit)[name])
    nie <- log(sum(terms_a) / sum(ref_terms))
    te <- nde + nie
    pm <- if (abs(te) > 1e-10) 100 * nie / te else NA_real_
    data.frame(group = a, measure = c("TE", "NDE", "NIE", "PM", tr),
               estimate = unname(c(te, nde, nie, pm, log(terms_a / ref_terms))))
  })
  out <- do.call(rbind, result)
  attr(out, "model") <- med
  out
}

mediation <- function(d) {
  d <- treatment(d)
  long <- censoring(d)$data
  main <- gformula(d)
  ipcw <- gformula(d, long = long, med = attr(main, "model"))
  rbind(data.frame(analysis = "Three groups", main),
        data.frame(analysis = "Four transitions", gformula(d, exposure = "transition")),
        data.frame(analysis = "Later CRP only", gformula(d, mediator = "later")),
        data.frame(analysis = "IPCW", ipcw))
}

# Independent participant resamples within each completed data set.
resample <- function(i, sets, b) {
  set.seed(2024000L + i)
  j <- (i - 1L) %% length(sets) + 1L
  d <- sets[[j]]
  n <- nrow(d)
  if (i <= b) {
    rows <- sample.int(n, n, replace = TRUE)
    return(mediation(d[rows, ])$estimate)
  }
  size <- if (i <= b + 100L) .8 else .5
  rows <- sample.int(n, round(n * size), replace = FALSE)
  gformula(treatment(d[rows, ]))$estimate
}

bootstrap <- function(sets, workers, b = 1000L) {
  stopifnot(b %% length(sets) == 0, b >= 2 * length(sets), workers >= 1)
  job <- seq_len(b + 200L)
  if (workers == 1) return(lapply(job, resample, sets, b))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, {
    library(survival)
    library(nnet)
    run_draw <- function(i) resample(i, sets, b)
    NULL
  })
  parallel::clusterExport(cl, c("sets", "b", "baseline", "updated", "treatment",
                                "observed_prob", "truncate_weight", "censoring",
                                "gformula", "mediation", "resample"), envir = environment())
  parallel::parLapplyLB(cl, job, "run_draw", chunk.size = 5L)
}

rubin <- function(q, u) {
  m <- length(q)
  within <- mean(u)
  between <- (1 + 1 / m) * var(q)
  se <- sqrt(within + between)
  df <- if (between == 0) Inf else (m - 1) * (1 + within / between)^2
  margin <- qt(.975, df) * se
  data.frame(estimate = mean(q), lower = mean(q) - margin, upper = mean(q) + margin,
             p = 2 * pt(-abs(mean(q) / se), df), df = df)
}

pool_cox <- function(rows) {
  x <- do.call(rbind, rows)
  keys <- c("analysis", "model", "term")
  key <- interaction(x[keys], drop = TRUE)
  pooled <- lapply(unique(key), function(k) {
    z <- x[key == k, ]
    stopifnot(nrow(z) == length(rows))
    p <- rubin(z$beta, z$variance)
    data.frame(z[1, keys], HR = exp(p$estimate), lower = exp(p$lower),
               upper = exp(p$upper), p = p$p)
  })
  do.call(rbind, pooled)
}

# Within-imputation bootstrap variances and between-imputation variability.
pool_mediation <- function(points, draws) {
  template <- points[[1]][c("analysis", "group", "measure")]
  q <- do.call(rbind, lapply(points, function(x) x$estimate))
  b <- length(draws) - 200L
  boot <- do.call(rbind, draws[seq_len(b)])
  imp <- rep(seq_len(nrow(q)), length.out = b)
  blocks <- split(seq_len(b), imp)
  stopifnot(ncol(boot) == ncol(q), all(is.finite(boot[, template$measure != "PM"])))
  out <- lapply(seq_len(ncol(q)), function(j) {
    meta <- template[j, ]
    if (meta$measure != "PM") {
      u <- vapply(blocks, function(k) var(boot[k, j]), numeric(1))
      p <- rubin(q[, j], u)
      return(data.frame(meta, estimate = exp(p$estimate), lower = exp(p$lower),
                        upper = exp(p$upper), interval = "Rubin"))
    }
    # Fieller interval for 100 * log(NIE) / log(TE).
    cols <- c(j - 3L, j - 1L)
    stopifnot(identical(template$measure[cols], c("TE", "NIE")))
    within <- lapply(blocks, function(k) cov(boot[k, cols]))
    V <- Reduce("+", within) / length(blocks) + (1 + 1 / nrow(q)) * cov(q[, cols])
    te <- mean(q[, cols[1]])
    nie <- mean(q[, cols[2]])
    crit <- qnorm(.975)^2
    a <- te^2 - crit * V[1, 1]
    h <- te * nie - crit * V[1, 2]
    c0 <- nie^2 - crit * V[2, 2]
    ci <- if (a > 0) 100 * (h + c(-1, 1) * sqrt(max(0, h^2 - a * c0))) / a else c(NA, NA)
    data.frame(meta, estimate = if (abs(te) > 1e-10) 100 * nie / te else NA,
               lower = ci[1], upper = ci[2], interval = if (a > 0) "Fieller" else "Unbounded")
  })
  do.call(rbind, out)
}

subsamples <- function(points, draws) {
  meta <- points[[1]]
  meta <- meta[meta$analysis == "Three groups", c("group", "measure")]
  lapply(c(.8, .5), function(f) {
    start <- length(draws) - if (f == .8) 200L else 100L
    x <- do.call(rbind, draws[start + seq_len(100L)])
    x[, meta$measure != "PM"] <- exp(x[, meta$measure != "PM"])
    p <- t(apply(x, 2, quantile, c(.5, .025, .975), na.rm = TRUE))
    data.frame(fraction = f, meta, median = p[, 1], p025 = p[, 2], p975 = p[, 3],
               replicates = colSums(is.finite(x)))
  }) |> do.call(what = rbind)
}

weight_summary <- function(d, method, variables) {
  do.call(rbind, lapply(variables, function(s) {
    w <- d[[s]]
    p <- quantile(w, c(.01, .5, .99), names = FALSE)
    data.frame(analysis = method, quantity = s, n = length(w), mean = mean(w),
               sd = sd(w), min = min(w), p01 = p[1], median = p[2], p99 = p[3],
               max = max(w), ess = if (s %in% c("p_num", "p_den")) NA else sum(w)^2 / sum(w^2))
  }))
}

# Wave 2 balance within the two wave 1 activity strata, using a common
# unweighted SD for all comparisons. Baseline predictors remain in the numerator.
balance <- function(d, label) {
  x <- model.matrix(reformulate(c(baseline, paste0(updated, "2"))), d)[, -1]
  # Remove baseline-predicted differences in wave 2 covariates.
  u <- model.matrix(reformulate(paste0(updated, "2")), d)[, -1]
  v <- model.matrix(reformulate(c("pa1", baseline)), d)
  res <- lm.fit(v, u)$residuals
  colnames(res) <- paste("Residual", colnames(u))
  x <- cbind(x, res)
  do.call(rbind, lapply(0:1, function(k) {
    yes <- d$pa1 == k & d$pa2 == 1
    no <- d$pa1 == k & d$pa2 == 0
    scale <- sqrt((apply(x[yes, ], 2, var) + apply(x[no, ], 2, var)) / 2)
    smd <- function(w) {
      avg <- function(i) colSums(x[i, ] * w[i]) / sum(w[i])
      ifelse(scale > 0, (avg(yes) - avg(no)) / scale, NA)
    }
    data.frame(analysis = label, pa1 = k, variable = colnames(x), raw = smd(rep(1, nrow(d))),
               sampling = smd(d$sw), iptw = smd(d$iptw), combined = smd(d$weight))
  }))
}

cox_models <- function(data) {
  d <- treatment(data)
  alt <- treatment(data, TRUE)
  ip <- censoring(d)
  stages <- list(character(), baseline[1:3], baseline[1:6], baseline)
  model <- function(data, terms, extended = FALSE) {
    if (extended) {
      coxph(reformulate(terms, "Surv(begin, days, event)"), data = data,
            weights = analysis_weight, cluster = id, robust = TRUE, ties = "efron")
    } else {
      coxph(reformulate(terms, "Surv(days, event)"), data = data,
            weights = weight, robust = TRUE, ties = "efron")
    }
  }
  extract <- function(fit, label, number, pattern) {
    beta <- coef(fit)
    stopifnot(all(is.finite(beta)))
    use <- grep(pattern, names(beta))
    data.frame(analysis = label, model = number, term = names(beta)[use],
               beta = unname(beta[use]), variance = unname(diag(vcov(fit))[use]))
  }
  results <- list()
  for (i in 1:4) {
    terms <- c("activity", stages[[i]])
    main <- model(d, terms)
    four <- model(d, c("transition", stages[[i]]))
    results[[length(results) + 1]] <- rbind(
      extract(main, "Three groups", i, "^activity"),
      extract(model(alt, terms), "Stricter threshold", i, "^activity"),
      extract(four, "Four transitions", i, "^transition"))
  }
  L <- c(1, -1, rep(0, length(coef(four)) - 2L))
  results[[length(results) + 1]] <- data.frame(
    analysis = "Four transitions", model = 4,
    term = "Active to inactive vs inactive to active",
    beta = sum(L * coef(four)), variance = drop(L %*% vcov(four) %*% L))
  ph <- as.data.frame(cox.zph(main)$table)
  ph$term <- rownames(ph)
  interaction_tests <- list()
  for (s in c("sex", "race")) {
    fit <- model(d, c("activity", baseline, paste0("activity:", s)))
    ix <- grep(":", names(coef(fit)))
    interaction_tests[[s]] <- list(beta = coef(fit)[ix], V = vcov(fit)[ix, ix])
    results[[length(results) + 1]] <- extract(fit, paste("Interaction with", s), 4,
                                             paste0("^activity|^", s))
  }
  trend <- function(x, label) {
    x$inactive_waves <- as.numeric(x$activity) - 1
    extract(model(x, c("inactive_waves", baseline)), label, 4, "inactive_waves")
  }
  alive <- d
  alive$days <- alive$status_days
  results <- rbind(do.call(rbind, results), trend(d, "Three groups"), trend(alt, "Stricter threshold"),
                   extract(model(ip$data, terms, TRUE), "IPCW", 4, "^activity"),
                   extract(model(alive, terms), "Alive at wave 16 including nonrespondents", 4, "^activity"))
  stats <- c("p_num", "p_den", "iptw_raw", "iptw", "sw", "product", "weight")
  weights <- rbind(weight_summary(d, "Three groups", stats),
                   weight_summary(alt, "Stricter threshold", stats),
                   do.call(rbind, lapply(13:15, function(j) {
                     z <- ip$data[ip$data$begin == ip$data[[paste0("t", j)]] &
                                    !is.na(ip$data[[paste0("t", j)]]), ]
                     weight_summary(z, paste("IPCW", 1992 + 2 * j), c("ipcw", "analysis_weight"))
                   })))
  list(cox = results, interaction = interaction_tests, ph = ph, weights = weights,
       balance = rbind(balance(d, "Three groups"), balance(alt, "Stricter threshold")),
       retention = ip$counts)
}

joint_tests <- function(fits) {
  do.call(rbind, lapply(c("sex", "race"), function(s) {
    vals <- lapply(fits, function(f) f$interaction[[s]])
    q <- do.call(rbind, lapply(vals, function(x) x$beta))
    u <- Reduce("+", lapply(vals, function(x) x$V)) / nrow(q)
    total <- u + (1 + 1 / nrow(q)) * cov(q)
    stat <- drop(crossprod(colMeans(q), solve(total, colMeans(q))))
    data.frame(modifier = s, chisq = stat, df = ncol(q),
               p = pchisq(stat, ncol(q), lower.tail = FALSE))
  }))
}

descriptives <- function(d, grouping) {
  g <- d[[grouping]]
  lapply(c(baseline, "trajectory"), function(s) {
    x <- d[[s]]
    if (is.factor(x)) {
      tab <- table(x, g)
      y <- cbind(Overall = rowSums(tab), tab)
      p <- chisq.test(tab, correct = FALSE)$p.value
      data.frame(variable = s, category = rep(rownames(y), ncol(y)),
                 group = rep(colnames(y), each = nrow(y)), n = as.vector(y),
                 percent = as.vector(100 * prop.table(y, 2)), mean = NA, sd = NA, p = p)
    } else {
      bygroup <- c(list(Overall = x), split(x, g))
      p <- anova(lm(x ~ g))[1, "Pr(>F)"]
      data.frame(variable = s, category = "", group = names(bygroup), n = lengths(bygroup),
                 percent = NA, mean = sapply(bygroup, mean), sd = sapply(bygroup, sd), p = p)
    }
  }) |> do.call(what = rbind)
}

crp_means <- function(d) {
  do.call(rbind, lapply(1:3, function(i) {
    x <- split(d[[paste0("crp", i)]], d$trajectory)
    avg <- sapply(x, mean)
    margin <- sapply(x, function(z) qt(.975, length(z) - 1) * sd(z) / sqrt(length(z)))
    data.frame(measurement = i, trajectory = names(x), n = lengths(x),
               mean = avg, lower = avg - margin, upper = avg + margin)
  }))
}

mortality <- function(d, group) {
  g <- d[[group]]
  km <- survfit(Surv(days, event) ~ g, data = d)
  lr <- survdiff(Surv(days, event) ~ g, data = d)
  tab <- data.frame(grouping = group, group = levels(g), n = as.vector(table(g)),
                    deaths = as.vector(tapply(d$event, g, sum)),
                    censored_early = as.vector(tapply(d$lost, g, sum)),
                    person_years = as.vector(tapply(d$days, g, sum)) / 365.25,
                    logrank_p = pchisq(lr$chisq, nlevels(g) - 1, lower.tail = FALSE))
  s <- summary(km, times = (0:6) * 365.25)
  curve <- data.frame(grouping = group, group = sub("^g=", "", s$strata),
                      year = s$time / 365.25, at_risk = s$n.risk, risk = 1 - s$surv,
                      lower = 1 - s$upper, upper = 1 - s$lower)
  list(table = tab, curve = curve, fit = km)
}

write_results <- function(out, z, sets, fits, points, draws) {
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(x, name) {
    write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
  }
  stack <- function(x, f) do.call(rbind, lapply(seq_along(x), function(i) {
    data.frame(imputation = i, f(x[[i]]))
  }))
  save_table(z$flow, "sample_flow")
  save_table(z$endpoints, "follow_up")
  vars <- c(baseline, paste0(updated, "2"))
  missing <- colSums(is.na(z$x[vars]))
  save_table(data.frame(variable = vars, missing, percent = 100 * missing / nrow(z$x)),
             "missing_covariates")
  events <- attr(sets, "events")
  if (!is.null(events)) save_table(events, "imputation_log")
  d <- treatment(sets[[1]])
  save_table(stack(sets, function(x) descriptives(treatment(x), "activity")), "table1_by_imputation")
  save_table(crp_means(d), "crp_means")
  m <- lapply(c("activity", "transition"), function(s) mortality(d, s))
  save_table(rbind(m[[1]]$table, m[[2]]$table), "mortality")
  save_table(rbind(m[[1]]$curve, m[[2]]$curve), "kaplan_meier")
  save_table(fits[[1]]$retention, "retention")
  for (name in c("ph", "weights", "balance")) {
    save_table(stack(fits, function(x) x[[name]]), name)
  }
  cox <- pool_cox(lapply(fits, function(x) x$cox))
  save_table(cox, "cox")
  save_table(joint_tests(fits), "interaction_tests")
  mediation_results <- pool_mediation(points, draws)
  save_table(mediation_results, "mediation")
  save_table(subsamples(points, draws), "subsamples")
  draw_figures(out, m, cox, crp_means(d), mediation_results)
  pkgs <- c("haven", "tidyselect", "mice", "rpart", "survival", "nnet")
  versions <- vapply(pkgs, function(p) as.character(packageVersion(p)), character(1))
  writeLines(c(R.version.string, paste(pkgs, versions),
               sprintf("Imputations %d", length(sets)),
               sprintf("Bootstrap replicates %d", length(draws) - 200L)),
             file.path(out, "sessionInfo.txt"))
}

draw_figures <- function(out, mortality, cox, crp, effects) {
  cols <- c("#146483", "#BC5427", "#674A8D", "#31826B", "#983950")
  pdf(file.path(out, "figures.pdf"), width = 9, height = 6.4, useDingbats = FALSE)
  on.exit(dev.off())
  par(mar = c(4.8, 4.8, 3, 2), las = 1, bty = "l", family = "Helvetica")
  plot(NA, xlim = c(0.95, 3.9), ylim = c(0, max(crp$upper) * 1.04), xaxt = "n",
       xlab = "CRP measurement", ylab = "Mean CRP (mg/L)", main = "CRP trajectories")
  axis(1, 1:3)
  abline(h = 3, lty = 2, col = "grey55")
  labels <- unique(crp$trajectory)
  for (i in seq_along(labels)) {
    s <- crp[crp$trajectory == labels[i], ]
    lines(1:3, s$mean, type = "b", lwd = 2, pch = i + 14, col = cols[i])
    segments(1:3, s$lower, 1:3, s$upper, col = cols[i], lwd = 1.5)
  }
  legend("right", legend = labels, col = cols, lwd = 2, pch = 15:19, bty = "n", cex = .87)

  for (i in 1:2) {
    z <- mortality[[i]]
    groups <- if (i == 1) c("Active at both waves", "Active at one wave",
                            "Inactive at both waves") else z$table$group
    par(mar = c(9, 5, 3, 2))
    plot(z$fit, fun = "event", xscale = 365.25, col = cols, lwd = 2,
         xlim = c(0, 6 * 365.25), ylim = c(0, max(.40, max(z$curve$risk) * 1.06)), xaxs = "i", yaxs = "i",
         xlab = "Years since wave 13 interview", ylab = "Cumulative mortality",
         main = "All-cause mortality by physical activity", mark.time = FALSE)
    mtext("At risk", side = 1, line = 4, adj = 0, font = 2, cex = .85)
    for (j in seq_along(groups)) {
      n <- z$curve$at_risk[z$curve$group == z$table$group[j]]
      mtext(n, side = 1, line = 4 + j, at = (0:6) * 365.25, cex = .85, col = cols[j])
      points(-88, par("usr")[3] - (4.6 + j) * par("cxy")[2],
             xpd = NA, col = cols[j], pch = 15, cex = .7)
    }
    legend("topleft", legend = groups, col = cols, lwd = 2, bty = "n")
    tag <- if (i == 1) "Three groups" else "Four transitions"
    hr <- cox[cox$model == 4 & cox$analysis == tag, ][seq_along(groups[-1]), ]
    text_hr <- sprintf("%s    %.2f (%.2f, %.2f)", groups[-1], hr$HR, hr$lower, hr$upper)
    legend("bottomright", legend = text_hr, title = "Adjusted HR (95% CI)", bty = "n", cex = .85)
  }

  s <- effects[effects$analysis == "Three groups", ]
  layout(matrix(1:2, 2), heights = c(1, 1.55))
  par(mar = c(1, 1, 2, 1))
  plot.new()
  plot.window(c(0, 1), c(0, 5))
  title("A    Overall decomposition", adj = 0, cex.main = 1.1)
  text(.02, 4:1, c("Total", "Direct", "Indirect", "Proportion (%)"), adj = 0)
  for (i in 1:2) {
    x <- c(.45, .82)[i]
    a <- s[s$group == c("One", "Neither")[i], ][1:4, ]
    text(x, 4.9, c("Active at one wave", "Inactive at both waves")[i], font = 2, col = cols[i])
    value <- sprintf("%.3f (%.3f, %.3f)", a$estimate, a$lower, a$upper)
    value[4] <- if (is.na(a$lower[4])) sprintf("%.1f (unbounded)", a$estimate[4]) else
      sprintf("%.1f (%.1f, %.1f)", a$estimate[4], a$lower[4], a$upper[4])
    text(x, 4:1, value)
  }
  par(mar = c(4, 8, 2, 2))
  s <- s[s$measure %in% labels, ]
  plot(NA, xlim = range(c(1, s$lower, s$upper)), ylim = c(.5, 6), yaxt = "n",
       xlab = "Component ratio (95% CI) relative to active at both waves", ylab = "", bty = "n")
  title("B    Trajectory components", adj = 0, cex.main = 1.1)
  axis(2, at = 5:1, labels = labels, tick = FALSE, cex.axis = .9)
  segments(1, .5, 1, 5.35, lty = 2, col = "grey45")
  y <- 6 - match(s$measure, labels) + ifelse(s$group == "One", .13, -.13)
  idx <- ifelse(s$group == "One", 1, 2)
  segments(s$lower, y, s$upper, y, col = cols[idx], lwd = 2)
  points(s$estimate, y, col = cols[idx], pch = 15 + idx, cex = 1.1)
  legend("top", c("Active at one wave", "Inactive at both waves"),
         col = cols[1:2], pch = 16:17, bty = "n", horiz = TRUE, cex = .9)
}

main <- function(args) {
  input <- if (length(args)) args[1] else "data"
  output <- if (length(args) >= 2) args[2] else "results"
  workers <- if (length(args) >= 3) as.integer(args[3]) else 1L
  stopifnot(is.finite(workers), workers > 0)
  z <- cohort(read_hrs(input))
  print(z$flow, row.names = FALSE)
  print(z$endpoints, row.names = FALSE)
  sets <- impute(z, m = 10L, iterations = 5L)
  fits <- lapply(sets, cox_models)
  points <- lapply(sets, mediation)
  draws <- bootstrap(sets, workers, b = 1000L)
  write_results(output, z, sets, fits, points, draws)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
