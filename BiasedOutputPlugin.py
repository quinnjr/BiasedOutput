"""
Created on Thu Feb 01 14:19:06 2024
Updated on Sun Apr 07 18:14:32 2024
@author: vkeggers and virallyDanny
@description:

@Usage: `python xgboost.py --Genus <Genus>`
"""

import pandas as pd
import numpy as np
import xgboost
from xgboost import XGBClassifier
from sklearn.model_selection import train_test_split, KFold, cross_val_score
from sklearn.metrics import classification_report
import matplotlib.pyplot as plt
import argparse
import warnings
from sklearn.metrics import roc_curve, auc
warnings.filterwarnings('ignore')

# Create an argument parser object to parse the value of the --Genus argument to the genus variable
#parser = argparse.ArgumentParser(description='XGBoost model to predict the contamination of a genome assembly')
#parser.add_argument('--Genus', type=str, help='Genus of the the species of interest')
#args = parser.parse_args()
#genus = args.Genus

#genus = 'Caenorhabditis'

import PyIO
import PyPluMA
import sys

class BiasedOutputPlugin:
  def input(self, inputfile):
      self.parameters = PyIO.readParameters(inputfile)
  def run(self):
      pass
  def output(self, outputfile):
   genus = self.parameters["genus"]
   biasedOutput = pd.DataFrame(columns=[genus, 'Other'])

   for i in range(100):

    # Load SIDR stats tsv file to a pandas dataframe titled stats
    stats = pd.read_csv(PyPluMA.prefix()+"/"+self.parameters["stats"], sep='\t', header=0)

    # Make stats['Origin'] = 1 if stats['TopHit'] or stats['MostHits'] contain the genus name, else 0
    stats['Origin'] = np.where(stats['TopHit'].str.contains(genus, na=False) | stats['MostHits'].str.contains(genus, na=False), 1, 0)

    # Make a new dataframe titled trainingDF that only contains rows which do not equal 'No hits found' in the 'TopHit' column
    trainingDF = stats[stats['TopHit'] != 'No hits found']

    # Drop the 'TopHit' and 'MostHits' columns from the trainingDF dataframe
    trainingDF = trainingDF.drop(['TopHit', 'MostHits'], axis=1)

    # Create a variable titled "Train" that samples trainingDF with a random sampling 1/3 of the data in the dataframe
    Train = trainingDF.sample(frac=1/3, random_state=i)

    # Create training and testing datasets by separating based on the sampled indices
    stat1_train = trainingDF[trainingDF.index.isin(Train.index)].drop(['contig', 'Origin'], axis=1)
    stat1_test = trainingDF[~trainingDF.index.isin(Train.index)].drop(['contig', 'Origin'], axis=1)
    origin_train = trainingDF[trainingDF.index.isin(Train.index)]['Origin']
    origin_test = trainingDF[~trainingDF.index.isin(Train.index)]['Origin']

    # Calculate value counts for the 'Origin' column
    value_counts = origin_train.value_counts()

    # Ensure the values for 'Caenorhabditis' and 'Other' are present in value_counts
    caeno_count = value_counts.get(1, 0)
    other_count = value_counts.get(0, 0)

    # Append values to biasedOutput dataframe
    new_row = pd.DataFrame({genus: [caeno_count], 'Other': [other_count]})
    biasedOutput = pd.concat([biasedOutput, new_row], ignore_index=True)

   stat1_train.to_csv(outputfile+".stat1.train.tsv", sep="\t", index=False)
   origin_train.to_csv(outputfile+".origin.train.tsv", sep="\t", index=False)
   stat1_test.to_csv(outputfile+".stat1.test.tsv", sep="\t", index=False)
   origin_test.to_csv(outputfile+".origin.test.tsv", sep="\t", index=False)
   stats.to_csv(outputfile+".stats.tsv", sep="\t", index=False)
   # Save the biasedOutput dataframe to a new tsv file
   biasedOutput.to_csv(outputfile+".biasedOutput.tsv", sep='\t', index=False)
