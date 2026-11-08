# ST_Predict

Sys.setenv(KERAS_BACKEND = "torch")

library(reticulate)
library(tidyverse)
library(keras3)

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

#helper function connects dir to return spot_coor_tibble and spatial_count_tibble 

    #argument (image_path, regex)
    #argument (spot_coor_dir, regex)
    #argument (spatial_count_dir, regex)

    #identifies spot_coor_path
    #identifies spatial_count_path

    #loads spot_coor_path tibble
    #loads spatial_count_path tibble

    #mutates spatial_count tibble to combine x_y
        #mutate(x_y = paste0(x, "x", y)) %>% select(-c(x, y))

    #arranges tibbles by x_y, perhaps checks matching?

    #selects needed information (pixel_x, pixel_y, for example), removes rest, also makes coor integers, to avoid half pixels

    #returns spot_coor_tibble, spatial_count_tibble


#datset generator feeds into fit

    #argument (image_path_list, regex)
    #argument (spot_coor_dir, regex)
    #argument (spatial_count_dir, regex)
    #argument batchsize - based off of crop number * img number
    #argument shuffle_img
    #argument shuffle_crop

    #indicies_img for image_path_list
    #index counter

    #shuffle_img option

    #select current image path by index of indicies_img

    #helper function loads spot_coor and spatial_count for current image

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