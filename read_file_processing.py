# -*- coding: utf-8 -*-
"""
Created on Tue Jun 10 13:11:24 2025

@author: Terryn
"""

# script to help with compiling all the reads from the sample wells. This script will result in a csv file with all read count data
#################
#### Imports ####
#################

import pandas as pd
from os import listdir
import re


###################
#### Functions ####
###################




##############
#### Exec ####
##############
# pull in quant.sf data (read like csv)

# hard coded location of files:
base_direct = 'E:/RNA-Seqabf3abf4fer/All Reads from Salmon'
# to account for the two flow cells used per sample
lanes = ['Lane1','Lane2']

# list to contain dfs collected from running through the files
list_of_dfs = []
# iterate through the files
for lane in lanes:
    file_direct = '{}/{}'.format(base_direct,lane)
    folders = listdir(file_direct)
    
    for folder in folders:
        # uses regular expression to capture the well the data goes with from the folder's name
        # this is looking for a letter followed by two digits and returning the first match
        well = re.search(r'([a-zA-Z]\d\d)', folder).group(1)
        
        quant_file = 'quant.sf' # salmon file will end with this
        quant_file_direct = '{}/{}/{}'.format(file_direct,folder,quant_file)
        df = pd.read_csv(quant_file_direct,sep='\t')
        df['Well'] = well
        df['Lane'] = lane
        
        # adds the final df to the list so they can be concatenated
        list_of_dfs.append(df)
        
        
# concatenating all the dfs together
df = pd.concat(list_of_dfs)


# converting to gene name
#df_name_to_gene = pd.read_csv("E:/RNA-Seqabf3abf4fer/All Reads from Salmon/gene_name_map.csv")
df_name_to_gene = pd.read_csv('E:/RNA-Seqabf3abf4fer/gene_map.csv')


name_to_gene_dict = dict(zip(df_name_to_gene['AT'], df_name_to_gene['Gene']))

name_to_at_df = pd.read_csv("E:/RNA-Seqabf3abf4fer/nm_to_at.csv")
name_to_at_dict = dict(zip(name_to_at_df['NM'], name_to_at_df['AT']))

df['Name_AT'] = df['Name'].map(name_to_at_dict)

df['Gene'] = df['Name_AT'].map(name_to_gene_dict)



# adding the sample name

sample_name_df = pd.read_excel("E:/RNA-Seqabf3abf4fer/RNA sheet for RNA seq.xlsx")
sample_name_dict = dict(zip(sample_name_df['96 well plate #'], sample_name_df['Sample ID']))

# updating to match Well in file
sample_name_dict_final = {}
for key, value in sample_name_dict.items():
    if len(key) == 2 and key[1].isdigit():  # Check if it's a single-digit number (e.g., A1, B5)
        new_key = key[0] + '0' + key[1]
    else:
        new_key = key
    sample_name_dict_final[new_key] = value


df['Sample'] = df['Well'].map(sample_name_dict_final)

#%%

#df['Name'] = df['Name'].map(name_to_at_dict)

# saving to file

file_save_path = '{}/{}'.format(base_direct,'rna_seq_reads.csv')
df.to_csv(file_save_path, index = None)


# now a csv with the lanes combined
df_filled = df.fillna({'Gene': 'NA'})
df_grouped = df_filled.groupby(['Gene','Name_AT','Sample']).agg({'NumReads':'sum'}).reset_index()

#df_grouped = df.groupby(['Gene','Name_AT','Sample']).agg({'NumReads':'sum'}).reset_index()

file_save_path_grouped = '{}/{}'.format(base_direct,'rna_seq_reads_grouped.csv')
df_grouped.to_csv(file_save_path_grouped, index = None)


# pivoted gene and sample version

pivot_df = df_grouped.pivot_table(index='Name_AT', columns='Sample', values='NumReads')
pivot_df.to_csv('pivoted.csv')


# cleaned up pivoted df
# removing if not equivilent of 5 reads per sample

pivot_df_clean = pivot_df[pivot_df.apply(lambda row: True if sum(row)>5*64 else False, axis = 1)]
pivot_df_clean.to_csv('pivoted_clean.csv')
