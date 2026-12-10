# ST_Predict

Sys.setenv(KERAS_BACKEND = "torch")

library(tidyverse)
library(keras3)
library(tfdatasets)
library(tidymodels)

np <- import("numpy")

set_random_seed(0)

patch_pixel_radius = 112
interesting_features = c("KLHL17", "NOC2L")

#create train, val, test generators
source("implementations/get_test_train.R")

##### rough idea of actual training of CNN
net = keras_model_sequential(input_shape = c(patch_pixel_radius * 2, patch_pixel_radius * 2, 3)) %>%
    layer_rescaling(scale = 1/255) %>%
    layer_conv_2d(kernel_size = c(4, 4), filters = 32, activation = "relu") %>%
    layer_max_pooling_2d(pool_size = c(2, 2)) %>%
    layer_conv_2d(kernel_size = c(4, 4), filters = 64, activation = "relu") %>%
    layer_max_pooling_2d(pool_size = c(2, 2)) %>%
    layer_conv_2d(kernel_size = c(3, 3), filters = 128, activation = "relu") %>%
    layer_max_pooling_2d(pool_size = c(2, 2)) %>%
    layer_flatten() %>%
    layer_dense(units = 128, activation = "relu") %>%
    layer_dropout(rate = .5) %>%
    layer_dense(units = length(interesting_features))

active_net = compile(net, optimizer = 'adam', loss = "mean_squared_error", metric = "mae")

###if you don't want to retrain, and have pre-computed weights
# load_model_weights(active_net, filepath = "model.weights.h5")

history = active_net %>% fit(
    train_generator,
    validation_data = val_generator,
    epochs = 50
)

# ###if you want to save weights
# #save_model_weights(active_net, filepath = "model.weights.h5")

evaluation = active_net %>% evaluate(test_generator)
print(evaluation)

predictions = predict(active_net, test_generator)

residuals = (predictions - test_expression)

barplot(residuals[, 1])
barplot(residuals[, 2])

save_model(active_net, "models/newSPLIT.keras")

# avg_test_expression = mean(test_expression)