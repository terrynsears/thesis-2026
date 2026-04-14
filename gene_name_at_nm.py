# -*- coding: utf-8 -*-
"""
Created on Sun Jul 13 22:28:39 2025

@author: Terryn
"""

in_file = "E:/RNA-Seqabf3abf4fer/GCF_000001735.4/genomic.gtf"

import pandas as pd
import re

df = pd.read_csv(in_file, sep="\t", comment="#", header=None)
df.columns = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]

results_list = []
for x in df['attributes']:
    list_attributes = x.split('; ')
    gene_id_val = None
    transcript_id_val = None
    gene_val = None
    
    for attribute in list_attributes:
        if 'gene_id' in attribute:
            try:
                gene_id_val = re.findall(r'gene_id\s+"([^"]+)"', attribute)[0]
            except:
                print(attribute)
        elif 'orig_transcript_id' in attribute:
            #funneling away something we don't need
            filtering = True
            
        elif 'transcript_id "' in attribute:
            try:
                transcript_id_val = re.findall(r'transcript_id\s+"([^"]+)"', attribute)[0]
            except:
                if attribute == 'transcript_id ""':
                    transcript_id_val = 'NA'
                else:
                    print(attribute)
        elif 'gene "' in attribute:
            try:
                gene_val = re.findall(r'gene\s+"([^"]+)"', attribute)[0]
            except:
                print(attribute)
        
    results_list.append([gene_id_val,transcript_id_val,gene_val])
    
gene_map_df = pd.DataFrame(results_list, columns = ['gene_id','transcript_id','gene_name'])

gene_map_df_final = gene_map_df[['gene_id','gene_name']].drop_duplicates()
gene_map_df_final.columns = ['AT','Gene']

gene_map_df_final.to_csv('gene_map.csv', index = False)

nm_at_df_final = gene_map_df[['transcript_id','gene_id']].drop_duplicates()
nm_at_df_final.columns = ['NM','AT']

nm_at_df_final.to_csv('nm_to_at.csv', index = False)
