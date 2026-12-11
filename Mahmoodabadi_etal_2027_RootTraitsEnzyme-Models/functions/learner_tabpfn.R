# ==============================================================================
# learner_tabpfn.R  -- mlr3 learner for the TabPFN regressor (tabpfn >= 9, here TabPFN-3.5) via reticulate
# ==============================================================================
# A minimal project-local learner, modelled on mlr3extralearners' regr.tabpfn, so that
# TabPFN runs inside the same mlr3 resampling as the other learners without upgrading
# mlr3 core (mlr3extralearners' version requires mlr3 >= 1.8.0).
# Python: set RETICULATE_PYTHON to an interpreter with tabpfn installed before use.
# Factors are passed to TabPFN as categorical features (integer codes, 0-based, with
# the training levels reused at prediction time).

LearnerRegrTabPFN <- R6::R6Class("LearnerRegrTabPFN",
  inherit = mlr3::LearnerRegr,
  public = list(
    initialize = function() {
      ps <- paradox::ps(
        model_version = paradox::p_fct(c("V3_5", "V3_5_FAST", "V3", "V2_6", "V2_5", "V2"), tags = "train"),
        n_estimators  = paradox::p_int(lower = 1L, tags = "train"),
        random_state  = paradox::p_int(tags = "train"),
        device        = paradox::p_fct(c("cpu", "auto"), tags = "train"))
      ps$set_values(model_version = "V3_5", random_state = 0L, device = "cpu")
      super$initialize(id = "regr.tabpfn", param_set = ps,
                       feature_types = c("numeric", "integer", "factor"),
                       packages = "reticulate", label = "TabPFN regressor")
    }
  ),
  private = list(
    .as_matrix = function(X, lev) {
      for (f in names(lev)) X[[f]] <- match(as.character(X[[f]]), lev[[f]]) - 1L
      as.matrix(X)
    },
    .train = function(task) {
      pv  <- self$param_set$get_values(tags = "train")
      X   <- as.data.frame(task$data(cols = task$feature_names))
      fac <- names(X)[vapply(X, is.factor, logical(1))]
      lev <- lapply(X[fac], levels)
      tabpfn  <- reticulate::import("tabpfn")
      version <- reticulate::py_get_attr(reticulate::import("tabpfn.constants")$ModelVersion,
                                         pv$model_version)
      args <- list(version, device = pv$device, random_state = as.integer(pv$random_state))
      if (!is.null(pv$n_estimators)) args$n_estimators <- as.integer(pv$n_estimators)
      if (length(fac)) args$categorical_features_indices <- as.list(as.integer(match(fac, names(X)) - 1L))
      reg <- do.call(tabpfn$TabPFNRegressor$create_default_for_version, args)
      reg$fit(private$.as_matrix(X, lev), task$truth())
      list(model = reg, levels = lev, features = names(X))
    },
    .predict = function(task) {
      m <- self$model
      X <- as.data.frame(task$data(cols = m$features))
      list(response = as.numeric(reticulate::py_to_r(m$model$predict(private$.as_matrix(X, m$levels)))))
    }
  )
)
