#get patch file paths
Sys.setenv(KERAS_BACKEND = "torch")

library(tfdatasets)
library(tidymodels)
library(tidyverse)
library(keras3)

np <- import("numpy")

set_random_seed(0)

batch_size = 32L
test_size = 0.2
validation_size = 0.1

patch_paths = list.dirs("patches", full.names = FALSE, recursive = TRUE)
expression_paths = list.dirs("expressions", full.names = FALSE, recursive = TRUE)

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

train_patch = file.path("patches", train[nzchar(train)]) %>% list.files(full.names = TRUE, recursive = TRUE) %>% tools::file_path_sans_ext()
val_patch = file.path("patches", validation[nzchar(validation)]) %>% list.files(full.names = TRUE, recursive = TRUE) %>% tools::file_path_sans_ext()
test_patch = file.path("patches", test[nzchar(test)]) %>% list.files(full.names = TRUE, recursive = TRUE) %>% tools::file_path_sans_ext()

train_exp = file.path("expressions", train[nzchar(train)]) %>% list.files(full.names = TRUE, recursive = TRUE) %>% tools::file_path_sans_ext()
val_exp = file.path("expressions", validation[nzchar(validation)]) %>% list.files(full.names = TRUE, recursive = TRUE) %>% tools::file_path_sans_ext()
test_exp = file.path("expressions", test[nzchar(test)]) %>% list.files(full.names = TRUE, recursive = TRUE) %>% tools::file_path_sans_ext()

train_patch = sub("patches/", "", train_patch)
val_patch = sub("patches/", "", val_patch)
test_patch = sub("patches/", "", test_patch)

train_exp = sub("expressions/", "", train_exp)
val_exp = sub("expressions/", "", val_exp)
test_exp = sub("expressions/", "", test_exp)

train = intersect(train_patch, train_exp)
validation = intersect(val_patch, val_exp)
test = intersect(test_patch, test_exp)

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
    }))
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
train_generator = tensor_slices_dataset(list(train, tf$cast(train_expression, dtype = tf$float32))) %>%
    dataset_shuffle(buffer_size = as.integer(length(train))) %>%
    dataset_map(map_from_path, num_parallel_calls = tf$data$AUTOTUNE) %>%
    dataset_batch(batch_size) %>%
    dataset_prefetch(buffer_size = tf$data$AUTOTUNE)

val_generator = tensor_slices_dataset(list(validation, tf$cast(val_expression, dtype = tf$float32))) %>%
    dataset_shuffle(buffer_size = as.integer(length(train))) %>%
    dataset_map(map_from_path, num_parallel_calls = tf$data$AUTOTUNE) %>%
    dataset_batch(batch_size) %>%
    dataset_prefetch(buffer_size = tf$data$AUTOTUNE)

test_generator = tensor_slices_dataset(list(test, tf$cast(test_expression, dtype = tf$float32))) %>%
    dataset_map(map_from_path, num_parallel_calls = tf$data$AUTOTUNE) %>%
    dataset_batch(batch_size) %>%
    dataset_prefetch(buffer_size = tf$data$AUTOTUNE)