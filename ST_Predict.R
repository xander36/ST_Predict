# ST_Predict

Sys.setenv(KERAS_BACKEND = "torch")

library(reticulate)
library(tidyverse)
library(keras3)
library(tools)
library(tfdatasets)
library(magick)

# pil <- import("PIL")
# np <- import("numpy", convert = FALSE)

set_random_seed(0)

batch_size = 56
patch_pixel_radius = 300
interesting_features = c("NOC2L", "PLEKHN1")

###general idea###

#should later adjust to store crops and return file paths?
#Cropping function helps datset generator by providing cropped image handlers
#Takes as arguments an image file_path, a coordinate x y tuple, and square_radius to define cropping range
#For example, using square_radius = 30 will result in a 60x60 pixel image

# get_crop_image <- function(file_path, coordinate, square_radius) {
    
#     # image_handle <- pil$Image$open(file_path)

#     x = coordinate[1]
#     y = coordinate[2]
  
#     crop_boundaries = c(x-square_radius, y-square_radius, x+square_radius, y+square_radius) #left, upper, right, lower
    
#     # crop <- np$array(image_handle$crop(crop_boundaries))
  
#     # image_handle$close()
    
#     return (list(img = file_path, bounds = crop_boundaries)) #returns the cropped image handler. If the boundaries go outside the image, PIL automatically pads with zero values
# }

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


#Helper function connects dir to return a joined coordinate/spatial count tibble
#Takes as arguments a relative image_path, and two tuples: spot_coor_dir, and spatial_count_dir, with corresponding file path addons.
#For example, you might call
# get_coor_spatial_tibble("A1.jpg", c("data/her2st/spot-selections", "_selection.tsv.gz"), c("data/her2st/count-matrices/count-matrices", ".tsv.gz"))
get_coor_spatial_tibble <- function(image_path, spot_coor_dir, spatial_count_dir, warning = FALSE, drop_label = TRUE) {
  
    id <- file_path_sans_ext(image_path) #extracts the image id
  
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
        lost_from_right = anti_join(spot_coor_tibble, spatial_count_tibble, by = "x_y") %>% pull(x_y)
        lost = union(lost_from_left, lost_from_right)
        if (length(lost) > 0) {
            print(paste0("Warning!!! Spacial Data and Spot Coordinates do not align for ", image_path, ", alignment lost data."))
            print("missing the following:")
            print(lost)
        }
    }
    
    coor_spatial_tibble = inner_join(spot_coor_tibble, spatial_count_tibble, by = "x_y") %>%
        select(c(pixel_x, pixel_y, x_y, all_of(interesting_features)))
  
    if (drop_label) {
       coor_spatial_tibble = coor_spatial_tibble %>% select(-x_y)
    }
    
    return (coor_spatial_tibble) #aligned tibble is returned in same order as coordinates appear in spot file
}

#datset generator feeds into fit, iterating over input data by batch
#spot_coor_dir and spatial_count_dir are tuples, with both the path and the file add on after the ID, respectively
#batchsize corresponds to the number of patches per return
#example would be get_dataset("data/her2st/images/images/HE", c("data/her2st/spot-selections", "_selection.tsv.gz"), c("data/her2st/count-matrices/count-matrices", ".tsv.gz"), 32)
get_dataset <- function(image_dir, spot_coor_dir, spatial_count_dir, batchsize, shuffle = FALSE) {
    #connect every tibble to every image, to avoid rereading the tibble, instead make a list of everything
        #helper function get_coor_spatial_tibbles loads spot_coor and spatial_count for current image  
    
    #list of every list(crop_handle, spatial_data) pair
    dataset_img_path = NULL
    dataset_coors = NULL
    dataset_spatial = NULL
    
    # for (img in list.files(image_dir)) {
    for (img in c("A1.jpg", "A2.jpg")) {
        
        img_path = paste0(image_dir, "/", img)
        
        image_info <- image_info(image_read(img_path))
      
        coor_spatial_mat = get_coor_spatial_tibble(img, spot_coor_dir, spatial_count_dir, warning = FALSE) %>% as.matrix() %>% unname()
        
        coors = t(apply(coor_spatial_mat[, 1:2, drop = FALSE], 1, FUN = function(...) {get_crop_box(..., image_info)}))
        file_path = rep(img_path, nrow(coors)) %>% as.matrix()
        # spatial = apply(coor_spatial_mat[, 3:ncol(coor_spatial_mat)], 1, c, simplify = FALSE)
      
        dataset_spatial = rbind(dataset_spatial, coor_spatial_mat[, 3:ncol(coor_spatial_mat)])
        dataset_img_path = rbind(dataset_img_path, file_path)
        dataset_coors = rbind(dataset_coors, coors)
        # dataset_spatial = c(dataset_spatial, spatial)
    }

    t_img_paths <- tf$constant(dataset_img_path, dtype = tf$string)
    t_coors   <- tf$constant(dataset_coors, dtype = tf$float32)
    t_spatial <- tf$constant(dataset_spatial, dtype = tf$float32)
  
    return (list(img_paths = t_img_paths, coor = t_coors, spatials = t_spatial))
}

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
  
    return(list(image = img_cropped, label = section$spatial[2]))
}

dataset =  tensor_slices_dataset(data)

dataset <- dataset %>%
  dataset_map(parse_item, num_parallel_calls = tf$data$AUTOTUNE) %>%
  dataset_batch(batch_size = 1L) %>%
  dataset_prefetch(buffer_size = tf$data$AUTOTUNE)


test <- dataset %>% 
  dataset_take(1) %>% 
  as_iterator() %>% 
  iter_next() 

img_array <- as.array(test$image) %>%
  tf$squeeze(axis = 0L)
plot(as.raster(img_array / 255))

##### rough idea of actual training of CNN

#split into training, validation, and test images

#get dimension from one of the spatial coordinates

# net = keras_model_sequential() %>%
#   layer_rescaling(scale = 1/255, input_shape = c(patch_size, patch_size, 3)) %>%
#   layer_conv_2d(kernel_size = c(4, 4), filters = 128, activation = "relu") %>%
#   layer_max_pooling_2d(pool_size = c(2, 2)) %>%
#   layer_conv_2d(kernel_size = c(4, 4), filters = 64, activation = "relu") %>%
#   layer_max_pooling_2d(pool_size = c(4, 4)) %>%
#   layer_conv_2d(kernel_size = c(3, 3), filters = 32, activation = "relu") %>%
#   layer_max_pooling_2d(pool_size = c(4, 4)) %>%
#   layer_flatten() %>%
#   layer_dense(units = 128 * 4, activation = "relu") %>%
#   layer_dropout(rate = .5) %>%
#   layer_dense(units = output_dim, activation = "sigmoid")

# active_net = compile(net, optimizer = 'adam', loss = "mean_squared_error", metric = "accuracy")

#train_generator = dataset generator(train_imgs, batchsize, shuffle = TRUE)
#val_generator = dataset generator(val_imgs, batchsize, shuffle = FALSE)
#test_generator = dataset generator(test_imgs, batchsize, shuffle = FALSE)

# history = active_net %>% fit(
#   train_generator,
#   validation_data = val_generator,
#   epochs = 10
# )

# evaluation = active_net %>% evaluate(test_generator)
# print(evaluation)

# predictions = predict(active_net, test_generator)

  #class labels can be extracted using initial test_img paths, since shuffle is off

# test = parse_item(data$img_paths[[1]], data$coor[[1]], data$spatials[[1]])
# img_array <- as.array(test$image)
# plot(as.raster(img_array / 255))