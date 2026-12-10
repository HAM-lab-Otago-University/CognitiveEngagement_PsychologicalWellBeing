#!/usr/bin/env python
# coding: utf-8



import sys
import pandas as pd
import numpy as np
import os
import glob
import re
from functools import reduce

# First-level MRI predictions

def load_2level_features(base_path, model, data_type, modalities, set_tt):
    """
    Load first-level prediction and subject ID files by fold.

    Parameters:
    - base_path: base directory path
    - model: model name (e.g. 'RandomForest', 'PLS')
    - data_type: data folder (e.g. 'MRI', 'connectivity', etc.)
    - modalities: list of modality names
    - set_tt: 'test' or 'train'

    Returns:
    - Dictionary: {fold: merged DataFrame}
    """
    features_dict = {}

    for fold in range(5):
        mod_dict = {}
        
        # Search all CSV files in any subdir under: base/model/data_type/**/fold_{fold}
        search_pattern = os.path.join(base_path, model, data_type, '**', f'fold_{fold}', '*.csv')
        all_files = [f for f in glob.glob(search_pattern, recursive=True) if 'Archive' not in f]
    
        for modality in modalities:
            # Regex patterns to find prediction and ID files
            pred_regex = re.compile(rf'.*/.*{modality}.*pred_{set_tt}.*fold_{fold}.*\.csv$')
            id_regex = re.compile(rf'.*/.*{modality}.*fold_{fold}.*/{set_tt}_id_fold_{fold}\.csv$')
            
            pred_files = [f for f in all_files if pred_regex.match(f)]
            id_files = [f for f in all_files if id_regex.match(f)]

            if not pred_files or not id_files:
                print(f"⚠️ Missing file(s) for fold {fold}, modality {modality}, model {model}, data type {data_type}")
                continue

            pred_file = pred_files[0]
            id_file = id_files[0]

            df_pred = pd.read_csv(pred_file)
            df_id = pd.read_csv(id_file)

            if len(df_pred) != len(df_id):
                print(f"❌ Length mismatch in fold {fold}, modality {modality}")
                continue

            # Rename prediction columns to include modality name to avoid collisions
            df_pred_renamed = df_pred.rename(columns=lambda col: f"{modality}" if col != 'Subject' else col)
            df = pd.concat([df_id, df_pred_renamed], axis=1)
                        
            mod_dict[modality] = df

        features_dict[fold] = mod_dict

    # Merge modality data per fold
    merged_folds = {}
    for fold, mod_dict in features_dict.items():
        dfs = list(mod_dict.values())
        if not dfs:
            print(f"⚠️ No data to merge for fold {fold}")
            continue
        merged_df = reduce(lambda left, right: pd.merge(left, right, on='Subject', how='outer'), dfs)
        merged_df = merged_df.sort_values('Subject').reset_index(drop=True)
        merged_folds[fold] = merged_df

    return merged_folds


# Define modality options per data type
modality_options = {
    'MRI': ['CorticalThickness', 'GMVolume', 'SurfaceArea', 'SubcorticalVolume', 'GlobalVariables'],
    'connectivity': ['resting_state', 'task_scenes', 'task_words'],
    'fMRI': ['scenes-all_imag', 'scenes-remembering', 'words-difficulty', 'words-task'],
    'DTI': ['FA', 'length', 'MD', 'slCount',
            'radius2_meanlengthconnectome_4S156Parcels',
            'radius2_meanlengthconnectome_4S256Parcels',
            'radius2_meanlengthconnectome_4S456Parcels',
            'radius2_meanlengthconnectome_Gordon333Ext',
            'sift_invnodevol_radius2_countconnectome_4S156Parcels',
            'sift_invnodevol_radius2_countconnectome_4S256Parcels',
            'sift_invnodevol_radius2_countconnectome_4S456Parcels',
            'sift_invnodevol_radius2_countconnectome_Gordon333Ext',
            'sift_radius2_countconnectome_4S156Parcels',
            'sift_radius2_countconnectome_4S256Parcels',
            'sift_radius2_countconnectome_4S456Parcels',
            'sift_radius2_countconnectome_Gordon333Ext']
}

# ML_models applied at the first level and stacking algorithms
ML_models = ['RandomForest', 'ElasticNet', 'XGboost', 'PLS', 'KernelRidgeRegression']
data_types = ['MRI', 'connectivity', 'fMRI', 'DTI']
algorithms = ['RandomForest']

# Base directory
base_dir = 'data/derivatives'

# Precompute features for train and test (these loops run for all ML_models)
features_train = {}
for model in ML_models:
    features_train[model] = {}
    for data_type in data_types:
        modalities = modality_options.get(data_type, [])
        if not modalities:
            print(f"⚠️ No modalities defined for data type: {data_type}")
            continue
        print(f"Processing model: {model}, data type: {data_type}")
        merged_folds = load_2level_features(base_dir, model, data_type, modalities, 'train')
        features_train[model][data_type] = merged_folds

features_test = {}
for model in ML_models:
    features_test[model] = {}
    for data_type in data_types:
        modalities = modality_options.get(data_type, [])
        if not modalities:
            print(f"⚠️ No modalities defined for data type: {data_type}")
            continue
        print(f"Processing model: {model}, data type: {data_type}")
        merged_folds = load_2level_features(base_dir, model, data_type, modalities, 'test')
        features_test[model][data_type] = merged_folds


# Combine features across data types per fold for train and test
concat_features_train = {}
for model in features_train:
    concat_features_train[model] = {}
    for fold in range(5):
        dfs = []
        for data_type in features_train[model]:
            df = features_train[model][data_type].get(fold)
            if df is not None and not df.empty:
                dfs.append(df)
        if dfs:
            merged_df = reduce(lambda left, right: pd.merge(left, right, on='Subject', how='outer'), dfs)
            merged_df = merged_df.sort_values('Subject').reset_index(drop=True)
            concat_features_train[model][fold] = merged_df
        else:
            print(f"⚠️ No data found for model {model}, fold {fold}")

concat_features_test = {}
for model in features_test:
    concat_features_test[model] = {}
    for fold in range(5):
        dfs = []
        for data_type in features_test[model]:
            df = features_test[model][data_type].get(fold)
            if df is not None and not df.empty:
                dfs.append(df)
        if dfs:
            merged_df = reduce(lambda left, right: pd.merge(left, right, on='Subject', how='outer'), dfs)
            merged_df = merged_df.sort_values('Subject').reset_index(drop=True)
            concat_features_test[model][fold] = merged_df
        else:
            print(f"⚠️ No data found for model {model}, fold {fold}")

for model in ML_models:
    print(model)
    for i in range(5):
        print(concat_features_test[model][i].shape)


# Second-level random forest models
from sklearn.model_selection import GridSearchCV
from sklearn.metrics import mean_absolute_error, r2_score, mean_squared_error
from sklearn.ensemble import RandomForestRegressor
from sklearn.preprocessing import StandardScaler
from scipy.stats import pearsonr
import pickle

# Determine which combination to process based on command-line argument
if len(sys.argv) > 1:
    job_index = int(sys.argv[1])
    total_combinations = len(ML_models) * len(algorithms)
    if job_index < 0 or job_index >= total_combinations:
        print("Job index out of range.")
        sys.exit(1)
    chosen_ml_model = ML_models[job_index % len(ML_models)]
    chosen_algorithm = algorithms[job_index // len(ML_models)]
    print(f"Processing stacking for ML_model: {chosen_ml_model} with algorithm: {chosen_algorithm}")
else:
    print("No job index provided. Exiting.")
    sys.exit(1)

# Now process stacking only for the chosen combination
ML_model = chosen_ml_model
algorithm = chosen_algorithm

# Prepare cognitive scores (IDs and G-scores) for 5 folds
train_cog = []
test_cog = []
for fold in range(5):
    test_ids = pd.read_csv(f'data/derivatives/KFolds/fold_{fold}/test_id_fold_{fold}.csv')
    train_ids = pd.read_csv(f'data/derivatives/KFolds/fold_{fold}/train_id_fold_{fold}.csv')
    cog_test = pd.read_csv(f'data/g_scores/fold_{fold+1}/g_test.csv')
    cog_train = pd.read_csv(f'data/g_scores/fold_{fold+1}/g_train.csv')
    cog_test_id_data = pd.concat([test_ids, cog_test], axis=1)
    cog_train_id_data = pd.concat([train_ids, cog_train], axis=1)
    train_cog.append(cog_train_id_data)
    test_cog.append(cog_test_id_data)

# Prepare data for stacking export (for 5 folds)
stack_train_id = []
stack_train_data = []
stack_test_id = []
stack_test_data = []
cog_train_data = []
cog_test_data = []

for fold in range(5):
    train = concat_features_train[ML_model][fold]
    test = concat_features_test[ML_model][fold]

    train_stack = train.merge(train_cog[fold], on='Subject', how='left')
    test_stack = test.merge(test_cog[fold], on='Subject', how='left')

    # Select first column with IDs (overlap between G and features)
    train_id = pd.DataFrame(train_stack.iloc[:, 0])
    test_id = pd.DataFrame(test_stack.iloc[:, 0])
    
    stack_train_id.append(train_id)
    stack_test_id.append(test_id)
    stack_train_data.append(train_stack.iloc[:, 1:-1])
    stack_test_data.append(test_stack.iloc[:, 1:-1])
    cog_train_data.append(train_stack.iloc[:, -1:])
    cog_test_data.append(test_stack.iloc[:, -1:])

# Stacking: Process the chosen algorithm for the selected ML_model
base_path = f'results/stacking_no_ASL/{ML_model}_{algorithm}'
for fold in range(5):
    os.makedirs(f'{base_path}/fold_{fold}', exist_ok=True)
    stack_train_id[fold].to_csv(f'{base_path}/fold_{fold}/train_id_fold_{fold}.csv', index=False)
    stack_test_id[fold].to_csv(f'{base_path}/fold_{fold}/test_id_fold_{fold}.csv', index=False)
    stack_train_data[fold].to_csv(f'{base_path}/fold_{fold}/stacking_train_fold_{fold}.csv', index=False)
    stack_test_data[fold].to_csv(f'{base_path}/fold_{fold}/stacking_test_fold_{fold}.csv', index=False)
    cog_train_data[fold].to_csv(f'{base_path}/fold_{fold}/G_train_fold_{fold}.csv', index=False)
    cog_test_data[fold].to_csv(f'{base_path}/fold_{fold}/G_test_fold_{fold}.csv', index=False)

seed = 42
modality = "stacking"
model_result_test = []
model_result_train = []

for fold in range(5):
    stack_train = stack_train_data[fold]
    stack_test = stack_test_data[fold]
    y_train = cog_train_data[fold]
    y_test = cog_test_data[fold]
    
    # Scale features
    scaler_features = StandardScaler()
    X_train = pd.DataFrame(scaler_features.fit_transform(stack_train), columns=stack_train.columns)
    X_test = pd.DataFrame(scaler_features.transform(stack_test), columns=stack_test.columns)
    with open(f'{base_path}/fold_{fold}/scaler_features_fold_{fold}.pkl', "wb") as f:
        pickle.dump(scaler_features, f)
    X_train.to_csv(f'{base_path}/fold_{fold}/{modality}_train_scaled_fold_{fold}.csv', index=False)
    X_test.to_csv(f'{base_path}/fold_{fold}/{modality}_test_scaled_fold_{fold}.csv', index=False)
    
    parameters = {
        'n_estimators': [5000],
        'max_depth': [1, 2, 3, 4, 5, 6],
        'max_features': ['sqrt', 'log2']
    }
    regressor = RandomForestRegressor(random_state=seed)

    model = GridSearchCV(regressor, parameters, cv=5, n_jobs=17, verbose=4)
    print(f'Fitting {algorithm} to {modality} fold {fold}', flush=True)
    model.fit(X_train, y_train.values.ravel())
    
    # Save best model
    model_path = f'{base_path}/fold_{fold}/{algorithm}_model_fold_{fold}.pkl'
    with open(model_path, "wb") as f:
        pickle.dump(model, f)
    
    # Feature importance
    best_estim = model.best_estimator_
    importances = best_estim.feature_importances_
    feature_imp_df = pd.DataFrame({'Feature': X_train.columns, 'Gini Importance': importances}).sort_values('Gini Importance', ascending=False)
    feature_imp_df.to_csv(f'{base_path}/fold_{fold}/{modality}_{algorithm}_feature_importance_Gini_fold_{fold}.csv', index=False)
    print(feature_imp_df)
    
    # Predict test and train
    print(f'Predicting cognitive scores on test set for {modality} fold {fold}...', flush=True)
    y_pred_test = model.predict(np.array(X_test))
    pd.DataFrame(y_pred_test, columns=[f'g_pred_test_{modality}']).to_csv(f'{base_path}/fold_{fold}/{modality}_g_pred_test_fold_{fold}.csv', index=False)
    
    print(f'Predicting cognitive scores on train set for {modality} fold {fold}...', flush=True)
    y_pred_train = model.predict(np.array(X_train))
    pd.DataFrame(y_pred_train, columns=[f'g_pred_train_{modality}']).to_csv(f'{base_path}/fold_{fold}/{modality}_g_pred_train_fold_{fold}.csv', index=False)
    
    # Calculate performance metrics for test and train
    fold_result_test = {
        'Fold': fold,
        'Modality': modality,
        'Best_params': model.best_params_,
        'MSE': mean_squared_error(np.squeeze(y_test), np.squeeze(y_pred_test)),
        'MAE': mean_absolute_error(np.squeeze(y_test), np.squeeze(y_pred_test)),
        'R2': r2_score(np.squeeze(y_test), np.squeeze(y_pred_test)),
        'Pearson r': pearsonr(np.squeeze(y_test), np.squeeze(y_pred_test))[0]
    }
    results_df_test = pd.DataFrame([fold_result_test])
    results_df_test.to_csv(f'{base_path}/fold_{fold}/{modality}_fold_{fold}_{ML_model}_{algorithm}_result_test.csv', index=False)
    
    fold_result_train = {
        'Fold': fold,
        'Modality': modality,
        'Best_params': model.best_params_,
        'MSE': mean_squared_error(np.squeeze(y_train), np.squeeze(y_pred_train)),
        'MAE': mean_absolute_error(np.squeeze(y_train), np.squeeze(y_pred_train)),
        'R2': r2_score(np.squeeze(y_train), np.squeeze(y_pred_train)),
        'Pearson r': pearsonr(np.squeeze(y_train), np.squeeze(y_pred_train))[0]
    }
    results_df_train = pd.DataFrame([fold_result_train])
    results_df_train.to_csv(f'{base_path}/fold_{fold}/{modality}_fold_{fold}_{ML_model}_{algorithm}_result_train.csv', index=False)
    
    model_result_test.append(results_df_test)
    model_result_train.append(results_df_train)

result_df_test = pd.concat(model_result_test, axis=0).reset_index(drop=True)
result_df_test.to_csv(f'{base_path}/{modality}_{ML_model}_{algorithm}_result_test.csv', index=False)
agg_test = pd.DataFrame(result_df_test[['MSE', 'MAE', 'R2', 'Pearson r']].mean()).T
agg_test[''] = f'{ML_model}_{algorithm}'
agg_test.set_index([''], inplace=True)
agg_test.to_csv(f'{base_path}/{modality}_{ML_model}_{algorithm}_agg_test.csv')

result_df_train = pd.concat(model_result_train, axis=0).reset_index(drop=True)
result_df_train.to_csv(f'{base_path}/{modality}_{ML_model}_{algorithm}_result_train.csv', index=False)
agg_train = pd.DataFrame(result_df_train[['MSE', 'MAE', 'R2', 'Pearson r']].mean()).T
agg_train[''] = f'{ML_model}_{algorithm}'
agg_train.set_index([''], inplace=True)
agg_train.to_csv(f'{base_path}/{modality}_{ML_model}_{algorithm}_agg_train.csv')

