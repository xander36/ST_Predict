# ST_Predict

Sys.setenv(KERAS_BACKEND = "torch")

library(reticulate)
library(tidyverse)
library(keras3)
library(tools)

pil <- import("PIL")

set_random_seed(0)

batch_size = 56
patch_pixel_size = 30

###general idea###


#Cropping function helps datset generator by providing cropped image handlers
#Takes as arguments an image file_path, a coordinate x y tuple, and square_radius to define cropping range
#For example, using square_radius = 30 will result in a 60x60 pixel image
crop_image <- function(file_path, coordinate, square_radius) {
    
    image_handle <- pil$Image$open(file_path) #doesn't actually load full image, just provides a handle

    x = coordinate[1]
    y = coordinate[2]
  
    crop_boundaries = c(x-square_radius, y-square_radius, x+square_radius, y+square_radius) #left, upper, right, lower
    
    return (image_handle$crop(crop_boundaries)) #returns the cropped image handler. If the boundaries go outside the image, PIL automatically pads with zero values
}

# #Helper function connects image directory to spot_coor directory and spatial_count directory
# #Takes as function arguments the image_dir path, spot_coor_dir path, and spatial_count_dir path
# get_paths_tibble <- function(image_dir, spot_coor_dir, spatial_count_dir) {
#     images <- list.files(image_dir)
#     spot_coors <- list.files(spot_coor_dir)
#     spatial_counts <- list.files(spatial_count_dir)
  
#     path_map = tibble(
#       image_name = images,
#       spot_coor_name = spot_coors,
#       spatial_count_name = spatial_counts
#     )
    
#     return (path_map) #currently, assumes that all necessary files can be identified by alphanumeric order
# }

#Helper function connects dir to return a joined coordinate and spatial count tibble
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
        if ( !identical(
            pull(arrange(spot_coor_tibble, x_y), "x_y"), 
            arrange(spatial_count_tibble, x_y)[[1]]) 
            ) {
                print(paste0("Warning!!! Spacial Data and Spot Coordinates do not align for ", image_path, ", alignment lost data."))
        }
    }
    
    coor_spatial_tibble = inner_join(spot_coor_tibble, spatial_count_tibble, by = "x_y")
  
    if (drop_label) {
       coor_spatial_tibble = coor_spatial_tibble %>% select(-x_y)
    }

    return (coor_spatial_tibble) #aligned tibble is returned in same order as coordinates appear in spot file
    }

#datset generator feeds into fit

    #argument image_dir
    #argument (spot_coor_dir, id_addon)
    #argument (spatial_count_dir, id_addon)
    #argument batchsize - based off of crop number * img number
    #argument shuffle_img
    #argument shuffle_crop

    #indicies_img for file.list(image_dir)
    #index counter

    #shuffle_img option

    #select current image path by index of indicies_img

    #helper function get_coor_spatial_tibbles loads spot_coor and spatial_count for current image

    #indicies_crop for rows of spot_coor_dir and spatial_count_dir (previously aligned, and equal)
    #subindex counter for spot_coor_dir and spatial_count_dir

    #shuffle_crop option

    #return nested function generator

        #input_target_list instantiate

        #while size of input_target_list < batchsize

            #spec_coor = subindex_counter of indicies_crop row of spot_coor
            #spec_count = subindex_counter of indicies_crop row of spatial_count
            #update subindex_counter

            #img_crop = helper function crop_image gets img crop from current image path using spec_coor

            #append to (img_crop, spec_count) of input_target_list

            #if subindex_counter > indicies_crop:
                #index_counter += 1
                #if possible, update current image path and reset subindex_counter
                #if not, reset for new epoch and return input_target_list

        #return input_target_list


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