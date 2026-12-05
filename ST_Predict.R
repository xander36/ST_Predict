# ST_Predict

### Future steps:

#refactoring, abstracting, streamlining,
#adding label tracking
#adding multiple data source capacity
#adding visualization (perhaps overlapping on image and comparing actual versus predicted? or bargraph)
#adding model weight storage

Sys.setenv(KERAS_BACKEND = "torch")

library(reticulate)
library(tidyverse)
library(keras3)
library(tools)
library(tfdatasets)
library(magick)
library(tidymodels)

set_random_seed(0)

batch_size = 32
patch_pixel_radius = 50
interesting_features = c("NOC2L", "PLEKHN1") # this is important, because apparently not every spatial count has the same genes
images_dir = "data/her2st/images/images/HE"
spot_dir = c("data/her2st/spot-selections", "_selection.tsv.gz")
spatial_dir = c("data/her2st/count-matrices/count-matrices", ".tsv.gz")


###general idea, needs adjusting, current implementation is kind of fragile###


#Helper function connects directories to return a joined coordinate/spatial count tibble
#Takes as arguments a relative image_path, and two tuples: spot_coor_dir, and spatial_count_dir, with corresponding file path addons.
#For example, you might call
# get_coor_spatial_tibble("A1.jpg", c("data/her2st/spot-selections", "_selection.tsv.gz"), c("data/her2st/count-matrices/count-matrices", ".tsv.gz"))
get_coor_spatial_tibble <- function(image_path, spot_coor_dir, spatial_count_dir, warning = TRUE) {
  
    id = file_path_sans_ext(image_path) #extracts the image id
  
    spot_coor_path = paste0(spot_coor_dir[1], "/", id, spot_coor_dir[2]) #creates path to spot coordinates file
    spatial_count_path = paste0(spatial_count_dir[1], "/", id, spatial_count_dir[2]) #creates path to spatial counts file

    #reads in tibbles, ensures consistent naming for a spot, removes half pixels
    spot_coor_tibble = read_tsv(spot_coor_path) %>% 
        mutate(x_y = paste0(x, "x", y)) %>%
        select(c(x_y, pixel_x, pixel_y)) %>%
        mutate(across(where(is.numeric), round))
    spatial_count_tibble = read_tsv(spatial_count_path) %>% 
        rename_at(1, ~"x_y")

    if (warning) {
        lost_from_left = anti_join(spot_coor_tibble, spatial_count_tibble, by = "x_y") %>% pull(x_y)
        lost_from_right = anti_join(spatial_count_tibble, spot_coor_tibble, by = "x_y") %>% pull(x_y)
        lost = union(lost_from_left, lost_from_right)
        if (length(lost) > 0) {
            print(paste0("Warning!!! Spacial Data and Spot Coordinates do not align for ", image_path, ", alignment lost data."))
            print("missing the following:")
            print(lost)
        }
    }
    
    coor_spatial_tibble = inner_join(spot_coor_tibble, spatial_count_tibble, by = "x_y") %>%
        select(c(pixel_x, pixel_y, x_y, all_of(interesting_features)))
  
    # labels = coor_spatial_tibble %>% select(x_y)
    # if (drop_label) {
    # coor_spatial_tibble = coor_spatial_tibble %>% select(-x_y)
    # }
    
    return (coor_spatial_tibble) #aligned tibble is returned in same order as coordinates appear in spot file
}

#get_dataset provides a list of three matrices, which will be wrapped in tfdataset dataset generators
#spot_coor_dir and spatial_count_dir are tuples, with both the path and the file add on after the ID, respectively
#example would be get_dataset("data/her2st/images/images/HE", c("data/her2st/spot-selections", "_selection.tsv.gz"), c("data/her2st/count-matrices/count-matrices", ".tsv.gz"))
get_dataset <- function(image_dir, spot_coor_dir, spatial_count_dir, split) {    
    dataset_img_path = NULL
    dataset_coors = NULL
    dataset_spatial = NULL
    # dataset_labels = NULL
  
    training = split[1]
    validation = split[2]
    testing = split[3]
    
    for (img in list.files(image_dir)) {
    # for (img in c("A1.jpg")) {
        
        img_path = paste0(image_dir, "/", img)
        
        image_info = image_info(image_read(img_path))
      
        coor_spatial_tibble = get_coor_spatial_tibble(img, spot_coor_dir, spatial_count_dir, warning = FALSE)
        coor_spatial_mat = coor_spatial_tibble %>% select(-x_y) %>% as.matrix() %>% unname()
        # labels = coor_spatial_tibble %>% select(x_y) %>% as.matrix() %>% unname()
        
        coors = t(apply(coor_spatial_mat[, 1:2, drop = FALSE], 1, FUN = function(...) {get_crop_box(..., image_info)}))
        file_path = rep(img_path, nrow(coors)) %>% as.matrix()
      
        dataset_spatial = rbind(dataset_spatial, coor_spatial_mat[, 3:ncol(coor_spatial_mat)])
        dataset_img_path = rbind(dataset_img_path, file_path)
        dataset_coors = rbind(dataset_coors, coors)
        # dataset_labels = rbind(dataset_labels, labels)
    }
  
    random_train_validation_split = sample.int(nrow(dataset_img_path), size = floor((training+validation) * nrow(dataset_img_path)))
  
    split_train_validation = sample.int(length(random_train_validation_split), size = floor((validation/(training+validation)) * length(random_train_validation_split)))
    random_validation_split = random_train_validation_split[split_train_validation]
    random_train_split = random_train_validation_split[-split_train_validation]
  
    training = list(
        img_paths = dataset_img_path[random_train_split, , drop = FALSE],
        coors = dataset_coors[random_train_split, , drop = FALSE],
        spatials = dataset_spatial[random_train_split, , drop = FALSE]
    )
  
    validation = list(
        img_paths = dataset_img_path[random_validation_split, , drop = FALSE],
        coors = dataset_coors[random_validation_split, , drop = FALSE],
        spatials = dataset_spatial[random_validation_split, , drop = FALSE]
    )
  
    test = list(
        img_paths = dataset_img_path[-random_train_validation_split, , drop = FALSE],
        coors = dataset_coors[-random_train_validation_split, , drop = FALSE],
        spatials = dataset_spatial[-random_train_validation_split, , drop = FALSE]
    )
    # test_labels = labels[-random_train_validation_split, , drop = FALSE]
  
    # print(nrow(dataset_img_path))
    # print(nrow(training$img_paths) + nrow(validation$img_paths) + nrow(test$img_paths))
  
    # print(nrow(training$img_paths))
    # print(nrow(validation$img_paths))
    # print(nrow(test$img_paths))
  
    # print(intersect(random_train_split, random_validation_split)) #sanity check
    return (list(training = training, validating = validation, testing = test))
}

#converts dataset to format expected by tensorflow
convert_to_t = function(lst) {
  return (list(
    img_paths = tf$constant(lst$img_paths, dtype = tf$string),
    coors = tf$constant(lst$coors, dtype = tf$float32),
    spatials = tf$constant(lst$spatials, dtype = tf$float32)
  ))
}

#Cropping function helps dataset generator by providing a boundary box
#For example, using a patch_pixel_radius of 30 will result in a 60x60 pixel image
get_crop_box <- function(coordinate, img_dim) {
    x = coordinate[1]
    y = coordinate[2]
    
    bounds = c(
      (y-patch_pixel_radius) / (img_dim$height - 1), 
      (x-patch_pixel_radius) / (img_dim$width - 1), 
      (y+patch_pixel_radius) / (img_dim$height - 1), 
      (x+patch_pixel_radius) / (img_dim$width - 1)
    )
    
    return (bounds)
}

#used by generator to crop images and associate with spatial data
parse_item <- function(section) {
    img_raw = tf$io$read_file(section$img_path[1])
    img = tf$image$decode_jpeg(img_raw, channels = 3L)
    dim = as.integer(patch_pixel_radius * 2)

    img_cropped <- tf$image$crop_and_resize(
        tf$expand_dims(img, axis = 0L), 
        tf$expand_dims(section$coor, 0L),
        tf$constant(list(0L), dtype = tf$int32),
        tf$constant(c(dim, dim), dtype = tf$int32)
    )
  
    img_cropped = tf$squeeze(img_cropped, axis = 0L)
  
    return(list(img_cropped, section$spatials))
}

#returns training, validation, and testing dataset generators
setup_generators <- function(dataset_raw, reset = FALSE) {
    if (reset == TRUE) {
        print("Creating Training Dataset Generator...")
        training_generator = helper_scratch_generator(dataset_raw$training, "training")
        print("Creating Validation Dataset Generator...")
        validation_generator = helper_scratch_generator(dataset_raw$validating, "validating")
        print("Creating Testing Dataset Generator...")
        testing_generator = helper_scratch_generator(dataset_raw$testing, "testing")
    } else {
        training_generator = helper_precomputed_generator("training")
        validation_generator = helper_precomputed_generator("validating")
        testing_generator = helper_precomputed_generator("testing")
    }
    return(list(train = training_generator, val = validation_generator, test = testing_generator))
    }

#creates tensorflow dataset generator from scratch
helper_scratch_generator <- function(regular_dataset_section, cache_type) {
    cache_directory = paste0("cache/", cache_type, "/")
    dir.create(cache_directory, recursive = TRUE)
    generator = tensor_slices_dataset(convert_to_t(regular_dataset_section)) %>%
        dataset_map(parse_item, num_parallel_calls = tf$data$AUTOTUNE) %>%
        dataset_batch(batch_size = as.integer(batch_size)) %>%
        dataset_prefetch(buffer_size = tf$data$AUTOTUNE)
    generator$unbatch()$save(cache_directory)
    return (helper_precomputed_generator(cache_type))
}

#loads pre-cached tensorflow dataset generator
helper_precomputed_generator <- function(cache_type) {
    cache_directory = paste0("cache/", cache_type, "/")
    generator = tf$data$Dataset$load(cache_directory) %>%
        dataset_batch(batch_size = as.integer(batch_size)) %>%
        dataset_prefetch(buffer_size = tf$data$AUTOTUNE)
    return (generator)
}


### Sets up the Dataset Generators which feed into the Keras model
# If creating the dataset/generators from scratch, expect roughly 30 minutes of wait time
reset = "N"
if (dir.exists("cache")) {
    userprompt = "Previous dataset generators were previously cached to increase speed. Do you want to wipe the cache? (Y/N) "
    reset = readline(prompt = userprompt)
    while (reset != "Y" & reset != "N") {
        reset = readline(prompt = userprompt)
    }
} else {reset = "Y"}

if (reset == "Y") {
    unlink("cache", recursive = TRUE) #deletes the cache directory
    dataset_raw = get_dataset(images_dir, spot_dir, spatial_dir, c(3/4, 1/8, 1/8))
    generators = setup_generators(dataset_raw, reset = TRUE)
} else {
    print("HI :)") #if using the cache, we don't need to reload the dataset
    generators = setup_generators(c(), reset = FALSE)
}
###


# test <- testing_generator %>% 
#   dataset_take(1) %>% 
#   as_iterator() %>% 
#   iter_next()
# print(test[[1]])
# img_array <- as.array(test[1,])
# #   tf$squeeze(axis = 0L)
# plot(as.raster(img_array / 255))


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
# history = active_net %>% fit(
#     generators$train,
#     validation_data = generators$val,
#     epochs = 50
# )

###if you want to save weights
#save_model_weights(active_net, filepath = "model.weights.h5")

evaluation = active_net %>% evaluate(generators$test)
print(evaluation)

predictions = predict(active_net, generators$test)

print(predictions - dataset_raw$testing$spatials)