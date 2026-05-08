# ==========================================================================
# Simulation Category Variability - Bias and Category-Specific Sensitivity
# ==========================================================================
if (!require("pacman")) install.packages("pacman")
pacman::p_load(data.table, purrr, Rsolnp, doRNG)
parallel <- TRUE # fit on a parallel machine (Unix) or single core
if (parallel == TRUE) pacman::p_load(doFuture)

# ==========================================================================
n <- 200

m_l <- 0
m_h <- 1
sd_h <- 1
model <- "prototype"
effect <- "variability"
# ==========================================================================

# ==========================================================================
# Specifies goodness-of-fit function
# ==========================================================================
fits <- function(pars, d, gof = c("ll", "acc", "err", "both", "none")) {
  l1 <- pars["l1"]
  l0 <- pars["l0"]
  b1 <- pars["b1"]
  b0 <- pars["b0"]
  train <- d[["train"]]
  trans <- d[["trans"]]
  preds <- apply(trans, 1, function(i) {
    train[, .(s = sum(exp(-ifelse(c == 1, l1, l0) * abs(f1 - i[["f1"]])))), by = c][, 1 / (1 + (b0/b1) * (s[c == 0]/s[c == 1]))]
  })
  
  if(gof == "none") return(preds)
  if(gof == "ll")   return(-sum(dbinom(x = trans[, c], prob = preds, size = 1, log = TRUE)))
  if(gof == "ll_1") return(-sum(dbinom(x = trans[, c], prob = preds, size = 1, log = TRUE)[trans[, c] == 1]))
  if(gof == "acc")  return(100 * mean(round(preds) == trans[, c]))
  if(gof == "prec") return(100 * sum(round(preds) == 1 & trans[, c] == 1) / sum(round(preds) == 1))
  if(gof == "rec")  return(100 * sum(round(preds) == 1 & trans[, c] == 1) / sum(trans[, c] == 1))
  if(gof == "err")  return(100 * (1 - mean(round(preds) == trans[, c])))
  if(gof == "both") return(100 * (1 - mean(round(preds) == trans[, c])) - sum(dbinom(x = trans[, c], prob = preds, size = 1, log = TRUE)))
}

# ==========================================================================
# Specifies sampling function
# ==========================================================================
samples <- function(n, m_l, sd_l, m_h, sd_h, seed, effect = "variability", model = "prototype") {
  set.seed(seed)
  if (effect == "variability") {
    c0 <- rnorm(n, mean = m_l, sd = sd_l)
    c1 <- rnorm(n, mean = m_h, sd = sd_h)
  } else {
    n_majority <- round(n / (1 + sd_l))
    c0 <- rnorm(n_majority, mean = m_l, sd = sd_h)
    c1 <- rnorm(n - n_majority, mean = m_h, sd = sd_h)
  }
  # return(data.table(f1 = c(c0, c1), c = rep(c(0, 1), each = n)))
  len_train_c0 <- length(c0)/2; len_train_c1 <- length(c1)/2
  train <- data.table(f1 = c(c0[   1:len_train_c0 ], c1[   1:len_train_c1 ]), c = rep(c(0, 1), times = c(len_train_c0, len_train_c1)))
  trans <- data.table(f1 = c(c0[-c(1:len_train_c0)], c1[-c(1:len_train_c1)]), c = rep(c(0, 1), times = c(len_train_c0, len_train_c1)))
  
  if (model == "prototype") {
    train <- data.table(f1 = 0:1, c = 0:1)
  }
  
  return(list(train = train, trans = trans))
}

# ==========================================================================
# Specifies models (lambda and bias that can be free or constrained)
# ==========================================================================
LC_BC <- function(d, gof, eq = function(pars, d, gof) {c(sum(pars[3:4]), diff(pars[1:2]), diff(pars[3:4]))}, eb = c(1, 0, 0)) {
  m <- solnp(pars = c(l1 = 1, l0 = 1, b1 = .5, b0 = .5), fun = fits, 
             LB = c(.001, .001, 0, 0), UB = c(20, 20, 1, 1),
             eqfun = eq, eqB = eb, d = d, gof = gof) 
  list(
    pars = m$pars,
    gof  = tail(m$values, 1),
    acc  = fits(pars = m$pars, d = d, gof = "acc"),
    prec = fits(pars = m$pars, d = d, gof = "prec"),
    rec  = fits(pars = m$pars, d = d, gof = "rec")
  )
}

LF_BC <- function(d, gof) {
  eq <- function(pars, d, gof) {c(sum(pars[3:4]), diff(pars[3:4]))}
  eb <- c(1, 0)
  LC_BC(d = d, gof = gof, eq = eq, eb = eb)
}

LC_BF <- function(d, gof) {
  eq <- function(pars, d, gof) {c(sum(pars[3:4]), diff(pars[1:2]))}
  eb <- c(1, 0)
  LC_BC(d = d, gof = gof, eq = eq, eb = eb)
}

LF_BF <- function(d, gof) {
  eq <- function(pars, d, gof) {c(sum(pars[3:4]))}
  eb <- c(1)
  LC_BC(d = d, gof = gof, eq = eq, eb = eb)
}

model_list <- list(
  lc_bc = LC_BC,
  lf_bc = LF_BC,
  lc_bf = LC_BF,
  lf_bf = LF_BF
)

# ==========================================================================
# Fits models
# ==========================================================================
res <- as.data.table(expand.grid(sd_l = c(.01, .1, 1), rep = 101:300))
res[, id := as.character(1:.N)]
# res <- res[rep %between% c(151, 152) & sd_l %in% c(.01, 1)]

x1 <- Sys.time()
if (parallel == TRUE) {
  # registerDoMC(cores = detectCores())
  registerDoFuture()
  plan(multisession, workers = 4L)  ## on MS Windows
  res <- foreach(x = unique(res$id),
                 .combine = "rbind",
                 .inorder = FALSE, 
                 .packages = c("data.table", "purrr", "Rsolnp"),
                 .export = c("model_list", "fits", "samples", "LC_BC", "LF_BC", "LC_BF", "LF_BF")) %dorng% {
                   res[id == x, .(
                     sd_l, rep, model, 
                     variant = names(model_list),
                     fit = map(model_list, exec, 
                               d = samples(n, m_l, sd_l, m_h, sd_h, seed = rep, effect = effect, model = model), 
                               gof = "ll")), by = id]
                 }   
} else {
  res <- res[, .(
    sd_l, rep,
    model = names(model_list),
    fit = map(model_list, exec, 
              d = samples(n, m_l, sd_l, m_h, sd_h, seed = rep, effect = effect, model = model), 
              gof = "ll")), by = id]
}
x2 <- Sys.time()
x2 - x1

# saveRDS(res, "~/Projects/cogsci-2026/variability_100_prototype.rds")
# res <- readRDS("~/Projects/cogsci-2026/variability_both.rds")
res[, fit[[1]][[1]], by = .(id, sd_l, rep, model, variant)]

pars <- res[, as.list(fit[[1]][[1]]), by = .(id, sd_l, rep, model, variant)]
pars <- melt(pars, measure.vars = c("l1", "l0", "b1", "b0"), variable.name = "par")
pars <- dcast(pars[, mean(value), by = .(sd_l, model, variant, par)], sd_l + variant ~ model + par)

gofs <- res[, .(gof = fit[[1]][[2]], acc = fit[[1]][[3]], prec = fit[[1]][["prec"]], rec = fit[[1]][["rec"]]), by = .(id, sd_l, rep, model, variant)]
gofs <- melt(gofs, measure.vars = c("gof", "acc", "prec", "rec"), variable.name = "var")
gofs <- dcast(gofs[, .(mean(value, na.rm = T)), by = .(sd_l, model, variant, var)], sd_l + variant ~ model + var)
gofs <- merge(pars, gofs)

gofs <- gofs[, round(.SD, 2), by = .(sd_l, variant)]
gofs <- gofs[order(variant, sd_l)]

gofs[, exemplar_gof := -exemplar_gof]
gofs[, prototype_gof := -prototype_gof]

gofs[, c(1:3, 7:4, 8, 9)]
gofs[, !grepl("unif", colnames(gofs)), with = FALSE][, c(1, 5:6, 3, 4, 7:10)]
xtable::xtable(gofs[, c(1, 10:7, 16:15, 6:3, 12:11)], type = "latex")
xtable::xtable(gofs[, !grepl("unif|model", colnames(gofs)), with = FALSE], type = "latex")

