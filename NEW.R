# ST_Predict

Sys.setenv(KERAS_BACKEND = "torch")

# library(reticulate)
library(tidyverse)
library(keras3)
# library(arrow)
# library(tools)
library(tfdatasets)
# library(magick)
library(tidymodels)

np <- import("numpy")

set_random_seed(0)

batch_size = 32L
test_size = 0.2
validation_size = 0.1

patch_pixel_radius = 50
interesting_features = c("KLHL17", "NOC2L")


#get patch file paths
patch_paths = tools::file_path_sans_ext(list.files("patches", recursive = TRUE))
expression_paths = tools::file_path_sans_ext(list.files("expressions", recursive = TRUE))

patch_paths = intersect(patch_paths, expression_paths)

#split patch file paths into training, validating, and testing sets
training_size = 1 - test_size - validation_size
random_train_validation_split = sample.int(length(patch_paths), size = floor((training_size+validation_size) * length(patch_paths)))
split_train_validation = sample.int(length(random_train_validation_split), size = floor((validation_size/(training_size+validation_size)) * length(random_train_validation_split)))

random_validation_split = random_train_validation_split[split_train_validation]
random_train_split = random_train_validation_split[-split_train_validation]

train = patch_paths[random_train_split]
validation = patch_paths[random_validation_split]
test = patch_paths[-random_train_validation_split]

#verify the split worked for sanity
print(length(patch_paths) == length(train) + length(validation) + length(test))
print(intersect(train, validation))
print(intersect(validation, test))
print(intersect(train, test))

print(length(train))
print(length(validation))
print(length(test))

#retrieve expression data
get_expression <- function(paths){
    npy_paths = paste0("expressions/", paths, ".npy")
    labels_mat = do.call(rbind, lapply(npy_paths, function(p) {
        as.numeric(np$load(p))
    })) %>% tf$cast(dtype = tf$float32)
    return (labels_mat)
}
train_expression = get_expression(train)
val_expression = get_expression(validation)
test_expression = get_expression(test)

# tell tensorflow how to map the file paths
map_from_path <- function(file_path, expression){
    image_path = tf$strings$join(list("patches/", file_path, ".jpg"))

    image = tf$io$read_file(image_path) %>%
        tf$io$decode_image(channels = 3L, expand_animations = FALSE) %>%
        tf$cast(tf$float32) #/ 255.0
    
    return (list(image, expression))
}

#define a dataset generator for each train/val/test set
train_generator = tensor_slices_dataset(list(train, train_expression)) %>%
    dataset_shuffle(buffer_size = as.integer(length(train))) %>%
    dataset_map(map_from_path, num_parallel_calls = tf$data$AUTOTUNE) %>%
    dataset_batch(batch_size) %>%
    dataset_prefetch(buffer_size = tf$data$AUTOTUNE)

val_generator = tensor_slices_dataset(list(validation, val_expression)) %>%
    dataset_shuffle(buffer_size = as.integer(length(train))) %>%
    dataset_map(map_from_path, num_parallel_calls = tf$data$AUTOTUNE) %>%
    dataset_batch(batch_size) %>%
    dataset_prefetch(buffer_size = tf$data$AUTOTUNE)

test_generator = tensor_slices_dataset(list(test, test_expression)) %>%
    dataset_map(map_from_path, num_parallel_calls = tf$data$AUTOTUNE) %>%
    dataset_batch(batch_size) %>%
    dataset_prefetch(buffer_size = tf$data$AUTOTUNE)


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

#if dataset is cached already, each epoch takes roughly one minute
history = active_net %>% fit(
    train_generator,
    validation_data = val_generator,
    epochs = 2
)

# ###if you want to save weights
# #save_model_weights(active_net, filepath = "model.weights.h5")

# evaluation = active_net %>% evaluate(test_generator)
# print(evaluation)

# predictions = predict(active_net, test_generator)

# print(predictions - dataset_raw$testing$spatials)