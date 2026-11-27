library(robDeepTS)

train_model_in_new_session <- function(model_training_function, dependencies = NULL, ...) {
  if (!is.null(dependencies)) {
    source(dependencies)
  }
  library(robDeepTS)
  # Define a wrapper function to run in a separate session
  session_train <- function(model_training_function, ...) {
    # Activate TensorFlow environment (if required)
    library(robDeepTS)
    
    # Run the model training function and return the trained model
    model <- model_training_function(...)
    return(model)
  }
  
  # Call the wrapper function in a separate R session
  result <- callr::r(
    session_train, 
    args = list(model_training_function = model_training_function, ...)
  )
  
  return(result)
}

train_and_predict_LSTM <- function(n_preds, loss = "mse", ...) {
    model <- LSTM(..., loss = loss)
    preds <- predict(model, steps_ahead = n_preds)
    return(preds)
}
