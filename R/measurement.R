.attach_measurement <- function(model, measurements, columns) {
  m <- BYOM::measurement_spec(measurements, columns)
  labels <- c(m$name, m$columns)
  reserved <- c("subjects", "trials", "lR", "lM", "racer", "winner", "component",
                "onset", "postn", ".factor", ".observation", ".data_index", names(model$p_types))
  if (any(.response_column(labels, model)) ||
      any(labels %in% reserved))
    stop("Use distinct names for the latent predictor, measurement, error SD and responses.")
  model$p_types <- c(model$p_types, m$defaults)
  model$transform$func[m$parameters] <- m$links
  model$sampled_by_default <- c(model$sampled_by_default, m$sampled)
  model$measurement <- m
  model
}
