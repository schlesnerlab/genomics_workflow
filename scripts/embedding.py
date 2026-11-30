import os
import sys
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from sklearn.preprocessing import StandardScaler
from torch.utils.data import DataLoader, TensorDataset

# ----------------------------
# 1. Read and Prepare the Data
# ----------------------------

# Define the header names for the input file.
header_names = [
    'ID', 'gene_name', 'gene_type', 'CADD_PHRED', 'is_plof', 'alphamissense',
    'SpliceAI_delta_score', 'PrimateAI_score', 'gnomADg_NFE_AF', 'gnomADg_AF',
    'condel_score', 'AbSplice_DNA', 'sift_score', 'polyphen_score',
    'Consequence_splice_region_variant', 'Consequence_inframe_deletion',
    'Consequence_missense_variant', 'Consequence_inframe_insertion',
    'Consequence_protein_altering_variant', 'DeepSEA_PC_1', 'DeepSEA_PC_2',
    'DeepSEA_PC_3', 'DeepSEA_PC_4', 'DeepSEA_PC_5', 'DeepSEA_PC_6'
]

# Read the input file (path provided as first argument) using space as the delimiter.
df = pd.read_csv(sys.argv[1], sep=' ', names=header_names)

# Split the dataframe into two parts:
# - 'df_splice' for splice-related features.
# - 'df_missense' for missense-related features.
df_splice = df[['SpliceAI_delta_score', 'AbSplice_DNA']]
df_missense = df[['sift_score', 'polyphen_score', 'condel_score', 'CADD_PHRED', 'alphamissense', 'PrimateAI_score']]

# Remove the columns that are now handled separately.
df.drop(columns=[
    'SpliceAI_delta_score', 'AbSplice_DNA', 'sift_score', 'polyphen_score',
    'condel_score', 'CADD_PHRED', 'alphamissense', 'PrimateAI_score',
    'Consequence_splice_region_variant', 'Consequence_inframe_deletion',
    'Consequence_missense_variant', 'Consequence_inframe_insertion',
    'Consequence_protein_altering_variant', 'DeepSEA_PC_1', 'DeepSEA_PC_2',
    'DeepSEA_PC_3', 'DeepSEA_PC_4', 'DeepSEA_PC_5', 'DeepSEA_PC_6'
], inplace=True)

# Set the device to GPU if available; otherwise, use CPU.
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

# ----------------------------
# 2. Define a Training Function
# ----------------------------

def train_encoder(model, dataloader, criterion, optimizer, device, num_epochs=50):
    """
    Train the provided model using data from the dataloader.
    
    Args:
        model: The PyTorch model to train.
        dataloader: DataLoader providing training batches.
        criterion: Loss function.
        optimizer: Optimizer to update model parameters.
        device: Device (CPU or GPU) to perform computations.
        num_epochs: Number of training epochs.
    """
    model.train()  # Set the model to training mode.
    for epoch in range(num_epochs):
        for batch in dataloader:
            # Move the current batch to the selected device.
            X_batch = batch[0].to(device)
            
            # Compute the model output.
            outputs = model(X_batch)
            
            # Use the mean of the input features as the target.
            target = X_batch.mean(dim=1, keepdim=True)
            loss = criterion(outputs, target)
            
            # Reset gradients, perform backpropagation, and update parameters.
            optimizer.zero_grad()
            loss.backward()
            optimizer.step()
        
        # Print loss every 10 epochs.
        if (epoch + 1) % 10 == 0:
            print(f'Epoch [{epoch+1}/50], Loss: {loss.item():.4f}')

# ----------------------------
# 3. Process Splice Data and Create Embedding
# ----------------------------

# Scale the splice features to have zero mean and unit variance.
scaler_splice = StandardScaler()
splice_scaled = scaler_splice.fit_transform(df_splice)

# Convert the scaled data into a PyTorch tensor.
X_splice = torch.tensor(splice_scaled, dtype=torch.float32)

# Create a dataset and a dataloader for the splice data.
dataset_splice = TensorDataset(X_splice)
dataloader_splice = DataLoader(dataset_splice, batch_size=10000, shuffle=True, num_workers=1)

# Define a simple encoder model that transforms 2 input features into 1 output.
class SpliceEncoder(nn.Module):
    def __init__(self):
        super(SpliceEncoder, self).__init__()
        self.fc1 = nn.Linear(2, 1)
    
    def forward(self, x):
        return self.fc1(x)

# Initialize the model, loss function, and optimizer for splice data.
splice_model = SpliceEncoder().to(device)
criterion = nn.MSELoss()
optimizer_splice = optim.Adam(splice_model.parameters(), lr=0.01)

# Train the splice encoder.
train_encoder(splice_model, dataloader_splice, criterion, optimizer_splice, device, num_epochs=50)

# Compute the splice embeddings after training.
splice_model.eval()  # Set the model to evaluation mode.
with torch.no_grad():
    splice_embeddings = splice_model(X_splice.to(device)).cpu().numpy()

# Add the splice embedding as a new column in the dataframe.
df['splice_embedding'] = splice_embeddings

# ----------------------------
# 4. Process Missense Data and Create Embedding
# ----------------------------

# Scale the missense features.
scaler_missense = StandardScaler()
missense_scaled = scaler_missense.fit_transform(df_missense)

# Convert the scaled missense data into a tensor.
X_missense = torch.tensor(missense_scaled, dtype=torch.float32)

# Create a dataset and dataloader for the missense data.
dataset_missense = TensorDataset(X_missense)
dataloader_missense = DataLoader(dataset_missense, batch_size=10000, shuffle=True, num_workers=1)

# Define an encoder model with one hidden layer for missense features.
class MissenseEncoder(nn.Module):
    def __init__(self):
        super(MissenseEncoder, self).__init__()
        self.fc1 = nn.Linear(6, 3)
        self.fc2 = nn.Linear(3, 1)
    
    def forward(self, x):
        x = torch.relu(self.fc1(x))
        return self.fc2(x)

# Initialize the model, loss function, and optimizer for missense data.
missense_model = MissenseEncoder().to(device)
optimizer_missense = optim.Adam(missense_model.parameters(), lr=0.01)

# Train the missense encoder.
train_encoder(missense_model, dataloader_missense, criterion, optimizer_missense, device, num_epochs=50)

# Compute the missense embeddings after training.
missense_model.eval()
with torch.no_grad():
    missense_embeddings = missense_model(X_missense.to(device)).cpu().numpy()

# Add the missense embedding as a new column in the dataframe.
df['missense_embedding'] = missense_embeddings

# ----------------------------
# 5. Normalize the Embeddings
# ----------------------------

def normalize_min_max(values, new_min=0, new_max=1):
    """
    Scale the input values to a new range [new_min, new_max].
    """
    old_min = np.min(values)
    old_max = np.max(values)
    return (values - old_min) / (old_max - old_min) * (new_max - new_min) + new_min

# Normalize both embeddings to the range [0, 1].
df['splice_embedding'] = normalize_min_max(df['splice_embedding'], 0, 1)
df['missense_embedding'] = normalize_min_max(df['missense_embedding'], 0, 1)

# ----------------------------
# 6. Save the Embedding Data
# ----------------------------

# Define the order for saving columns.
cols_order = ['ID', 'gene_name', 'gene_type', 'splice_embedding', 'missense_embedding',
              'is_plof', 'gnomADg_NFE_AF', 'gnomADg_AF', 'filter']
# Keep only columns that exist.
cols_order = [col for col in cols_order if col in df.columns]
df = df[cols_order]

# Save the column names (header) to a file.
header_filepath = os.path.join(sys.argv[2], 'anno_file_embedding_header.txt')
with open(header_filepath, 'w') as f:
    f.write(' '.join(df.columns.tolist()))

# Save the dataframe data (without header) to a file.
data_filepath = os.path.join(sys.argv[2], 'anno_file_embedding_data.txt')
df.to_csv(data_filepath, sep=' ', index=False, header=False)

# ----------------------------
# 7. Apply Filters Based on Embedding Thresholds and Save Subsets
# ----------------------------

# Initialize the 'filter' column as empty.
df['filter'] = ''

# Mark rows with 'is_plof' equal to 1.
df.loc[df['is_plof'] == 1, 'filter'] = 'plof'
df_plof = df.loc[df['filter'] == 'plof', ['ID', 'gene_name', 'filter']]

# Mark rows for the permissive missense threshold.
df.loc[df['missense_embedding'] >= 0.14, 'filter'] = 'missense_soft'
df_missense_soft = df.loc[df['filter'] == 'missense_soft', ['ID', 'gene_name', 'filter']]

# Mark rows for the permissive splice threshold.
df.loc[df['splice_embedding'] >= 0.015, 'filter'] = 'splice_soft'
df_splice_soft = df.loc[df['filter'] == 'splice_soft', ['ID', 'gene_name', 'filter']]

# Mark rows for the stringent missense threshold.
df.loc[df['missense_embedding'] >= 0.8, 'filter'] = 'missense_hard'
df_missense_hard = df.loc[df['filter'] == 'missense_hard', ['ID', 'gene_name', 'filter']]

# Mark rows for the stringent splice threshold.
df.loc[df['splice_embedding'] >= 0.2, 'filter'] = 'splice_hard'
df_splice_hard = df.loc[df['filter'] == 'splice_hard', ['ID', 'gene_name', 'filter']]

# Save the filtered subsets to their respective files.
df_plof.to_csv(os.path.join(sys.argv[2], 'anno_file_plof_embedding.txt'), sep=' ', index=False, header=False)
df_missense_soft.to_csv(os.path.join(sys.argv[2], 'anno_file_mis_soft_embedding.txt'), sep=' ', index=False, header=False)
df_missense_hard.to_csv(os.path.join(sys.argv[2], 'anno_file_mis_hard_embedding.txt'), sep=' ', index=False, header=False)
df_splice_soft.to_csv(os.path.join(sys.argv[2], 'anno_file_spl_soft_embedding.txt'), sep=' ', index=False, header=False)
df_splice_hard.to_csv(os.path.join(sys.argv[2], 'anno_file_spl_hard_embedding.txt'), sep=' ', index=False, header=False)
