import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression
from sklearn.metrics import root_mean_squared_error
from sklearn.model_selection import GroupShuffleSplit

X = np.load("breast_h_optimus_0_20261209/encodings.npy")
Y = pd.read_csv("breast_h_optimus_0_20261209/expression_log1p_cp10k.csv.gz", index_col="unit_id")
spots = pd.read_csv("breast_h_optimus_0_20261209/spots.csv.gz")

gss = GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=42)

train_idx, test_idx = next(gss.split(spots, groups=spots["patient"]))

train_Y = Y.iloc[train_idx]
test_Y = Y.iloc[test_idx]

train_X = X[train_idx]
test_X = X[test_idx]

# rf_clf = RandomForestRegressor(
#     n_estimators=100,
#     random_state=42,
#     n_jobs=-1
# )

# # Fit on training data and predict on test data
# rf_clf.fit(train_X, train_Y)
# y_pred = rf_clf.predict(test_X)

# r, p_value = pearsonr(test_Y, y_pred)
# print(f"Pearson r: {r:.4f}, p-value: {p_value:.4e}")
# print("RMSE RF:", root_mean_squared_error(test_Y, y_pred))

linr = LinearRegression()

linr.fit(train_X, train_Y)
y_pred = linr.predict(test_X)

r, p_value = pearsonr(test_Y, y_pred, axis = 0)

pearson_genes = pd.DataFrame({
    "genes" : Y.columns,
    "pearson" : r,
    "p-val" : p_value
}).sort_values(by="pearson", ascending=False)

r_cell, p_cell = pearsonr(test_Y, y_pred, axis = 1)

pearson_cell = pd.DataFrame({
    "cells" : test_Y.index,
    "pearson" : r_cell,
    "p-val" : p_cell
}).sort_values(by="pearson", ascending=False)

print("RMSE RF:", root_mean_squared_error(test_Y, y_pred))