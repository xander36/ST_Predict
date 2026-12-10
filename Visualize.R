residuals = (predictions - test_expression)

avg_test_expression_1 = mean(test_expression[, 1])
avg_res = predictions[, 1] - avg_test_expression_1

barplot(residuals[, 1]) # how far off the model is per patch
barplot(avg_res) # how far off just guessing by the average is per patch
barplot(residuals[,1] - avg_res) # how far off the model guess and the average guess is (should not be zero)

