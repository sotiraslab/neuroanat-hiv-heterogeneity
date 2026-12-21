# -------------------------- Structural ROIs --------------------------

cortical_ROIs = ['lh_caudalanteriorcingulate_volume', 'lh_caudalmiddlefrontal_volume', 'lh_cuneus_volume',
                 'lh_entorhinal_volume', 'lh_fusiform_volume', 'lh_inferiorparietal_volume',
                 'lh_inferiortemporal_volume', 'lh_isthmuscingulate_volume', 'lh_lateraloccipital_volume',
                 'lh_lateralorbitofrontal_volume', 'lh_lingual_volume', 'lh_medialorbitofrontal_volume',
                 'lh_middletemporal_volume', 'lh_parahippocampal_volume', 'lh_paracentral_volume',
                 'lh_parsopercularis_volume', 'lh_parsorbitalis_volume', 'lh_parstriangularis_volume',
                 'lh_pericalcarine_volume', 'lh_postcentral_volume', 'lh_posteriorcingulate_volume',
                 'lh_precentral_volume', 'lh_precuneus_volume', 'lh_rostralanteriorcingulate_volume',
                 'lh_rostralmiddlefrontal_volume', 'lh_superiorfrontal_volume', 'lh_superiorparietal_volume',
                 'lh_superiortemporal_volume', 'lh_supramarginal_volume', 'lh_frontalpole_volume',
                 'lh_transversetemporal_volume', 'lh_insula_volume', 'rh_caudalanteriorcingulate_volume',
                 'rh_caudalmiddlefrontal_volume', 'rh_cuneus_volume', 'rh_entorhinal_volume',
                 'rh_fusiform_volume', 'rh_inferiorparietal_volume', 'rh_inferiortemporal_volume',
                 'rh_isthmuscingulate_volume','rh_lateraloccipital_volume', 'rh_lateralorbitofrontal_volume',
                 'rh_lingual_volume', 'rh_medialorbitofrontal_volume', 'rh_middletemporal_volume',
                 'rh_parahippocampal_volume', 'rh_paracentral_volume', 'rh_parsopercularis_volume',
                 'rh_parsorbitalis_volume', 'rh_parstriangularis_volume', 'rh_pericalcarine_volume',
                 'rh_postcentral_volume', 'rh_posteriorcingulate_volume', 'rh_precentral_volume',
                 'rh_precuneus_volume', 'rh_rostralanteriorcingulate_volume', 'rh_rostralmiddlefrontal_volume',
                 'rh_superiorfrontal_volume', 'rh_superiorparietal_volume', 'rh_superiortemporal_volume',
                 'rh_supramarginal_volume', 'rh_frontalpole_volume', 'rh_transversetemporal_volume',
                 'rh_insula_volume']

subcortical_ROIs = ['Left-Lateral-Ventricle', 'Left-Cerebellum-White-Matter', 'Left-Cerebellum-Cortex',
                    'Left-Thalamus-Proper', 'Left-Caudate', 'Left-Putamen', 'Left-Pallidum',  '3rd-Ventricle',  
                    'Brain-Stem', 'Left-Hippocampus', 'Left-Amygdala', 'CSF', 'Left-Accumbens-area', 
                    'Right-Lateral-Ventricle',  'Right-Cerebellum-White-Matter', 'Right-Cerebellum-Cortex',
                    'Right-Thalamus-Proper', 'Right-Caudate', 'Right-Putamen', 'Right-Pallidum', 
                    'Right-Hippocampus', 'Right-Amygdala', 'Right-Accumbens-area', 'WM-hypointensities',
                    'CC_Posterior', 'CC_Mid_Posterior', 'CC_Central', 'CC_Mid_Anterior', 'CC_Anterior',
                    'lhCorticalWhiteMatterVol', 'rhCorticalWhiteMatterVol', 'CorticalWhiteMatterVol',
                    'SubCortGrayVol', 'TotalGrayVol']

fs_cols = cortical_ROIs + subcortical_ROIs

# -------------------------- ggseg aseg ROIs --------------------------

# removed 'lhCorticalWhiteMatterVol', 'rhCorticalWhiteMatterVol', 'CorticalWhiteMatterVol', 'SubCortGrayVol', 'TotalGrayVol',
# 'Left-Cerebellum-White-Matter', 'Right-Cerebellum-White-Matter', 'WM-hypointensities'. Replaced '3rd-Ventricle' with 'Third-Ventricle'
shortened_subcortical_ROIs= ['Left-Lateral-Ventricle', 'Left-Cerebellum-Cortex',
                    'Left-Thalamus-Proper', 'Left-Caudate', 'Left-Putamen', 'Left-Pallidum', '3rd-Ventricle',  
                    'Brain-Stem', 'Left-Hippocampus', 'Left-Amygdala', 'CSF', 'Left-Accumbens-area', 
                    'Right-Lateral-Ventricle',  'Right-Cerebellum-Cortex',
                    'Right-Thalamus-Proper', 'Right-Caudate', 'Right-Putamen', 'Right-Pallidum', 
                    'Right-Hippocampus', 'Right-Amygdala', 'Right-Accumbens-area', 
                    'CC_Posterior', 'CC_Mid_Posterior', 'CC_Central', 'CC_Mid_Anterior', 'CC_Anterior']

# this matches with shortened_subcortical_ROIs 
ggseg_subcortical_ROIs = ['Left-Lateral-Ventricle', 'Left-Cerebellum-Cortex',
                          'Left-Thalamus', 'Left-Caudate', 'Left-Putamen', 'Left-Pallidum',  '3rd-Ventricle',  
                          'Brain-Stem', 'Left-Hippocampus', 'Left-Amygdala', 'Csf', 'Left-Accumbens-Area', 
                          'Right-Lateral-Ventricle', 'Right-Cerebellum-Cortex',
                          'Right-Thalamus', 'Right-Caudate', 'Right-Putamen', 'Right-Pallidum', 
                          'Right-Hippocampus', 'Right-Amygdala', 'Right-Accumbens-Area', 
                          'CC_Posterior', 'CC_Mid_Posterior', 'CC_Central', 'CC_Mid_Anterior', 'CC_Anterior']

# ------------------------------ DTI ROIs ------------------------------

dti_ROIs = ['Anterior_Corpus_Callosum', 'Posterior_Corpus_Callosum', 'Cortico_Spinal_Tract_Left', 'Cortico_Spinal_Tract_Right',
       'Forceps_Major', 'Forceps_Minor', 'Frontal_Aslant_Tract_L', 'Frontal_Aslant_Tract_R', 'Frontal_occipital_fasciculus_L',
       'Frontal_occipital_fasciculus_R', 'Inferior_Longitudinal_Fasciculus_L', 'Inferior_Longitudinal_Fasciculus_R', 'Left_Cingulum',
       'Perforant_Pathway_Left', 'Perforant_Pathway_Right', 'Right_Cingulum', 'Superior_Longitudinal_Fasciculus_L',
       'Superior_Longitudinal_Fasciculus_R', 'Uncinate_Fasciculus_L', 'Uncinate_Fasciculus_R']

# use for radar plots
dti_ROIs_abbrev = ['ACC', 'Posterior CC', 'Corticospinal Tract L', 'Corticospinal Tract R',
       'Forceps Major', 'Forceps Minor', 'Frontal Aslant Tract L', 'Frontal Aslant Tract R', 'Frontal occipital fasciculus L',
       'Frontal occipital fasciculus R', 'InfLongFascL', 'Inferior Long Fasciculus R', 'Left Cingulum',
       'Perforant Pathway L', 'Perforant Pathway R', 'Right Cingulum', 'Superior Long Fasciculus L',
       'Superior Long Fasciculus R', 'Uncinate Fasciculus L', 'Uncinate Fasciculus R']

jhu_ROIs = ['Forceps major', 'Forceps minor', 'Corticospinal tract', 'Inferior fronto-occipital fasciculus', 
            'Inferior longitudinal fasciculus', 'Superior longitudinal fasciculus', 'Uncinate fasciculus', 'Cingulum (cingulate gyrus)']

jhu_ROIs_alias = ['Forceps_major', 'Forceps_minor', 'Corticospinal_tract', 'Inferior_fronto_occipital_fasciculus', 
            'Inferior_longitudinal_fasciculus', 'Superior_longitudinal_fasciculus', 'Uncinate_fasciculus', 'Cingulum_cingulate_gyrus']

biomarkers = ['CD4_CD8_ratio', 'recent_cd4', 'nadir_cd4', 'recent_viral_load', 'log_viral_load', 'recent_cd8']

cognition_cols = ['Learn_Z', 'Delay_Z', 'EF_Z', 'PM_Z', 'Lang_Z', 'GDS']
cognition_labels = ['Learning', 'Delayed recall', 'Executive function', 'Psychomotor/processing speed', 'Language', 'Global Deficit Score (GDS)']

# ------------------------------ ASL / CBF ROIs ------------------------------

blood_flow_cols = ['Global_CBF', 'Left_Cerebellum_Cortex', 'Left_Thalamus', 'Left_Caudate', 'Left_Putamen',
    'Left_Pallidum', 'Brain_Stem', 'Left_Hippocampus', 'Left_Amygdala', 'Left_Accumbens_area',
    'Left_VentralDC', 'Left_choroid_plexus', 'Right_Cerebellum_Cortex', 'Right_Thalamus', 'Right_Caudate',
    'Right_Putamen', 'Right_Pallidum', 'Right_Hippocampus', 'Right_Amygdala', 'Right_Accumbens_area',
    'Right_VentralDC', 'Right_choroid_plexus', 'ctx_lh_unknown', 'ctx_lh_bankssts', 'ctx_lh_caudalanteriorcingulate',
    'ctx_lh_caudalmiddlefrontal', 'ctx_lh_cuneus', 'ctx_lh_entorhinal', 'ctx_lh_fusiform', 'ctx_lh_inferiorparietal',
    'ctx_lh_inferiortemporal', 'ctx_lh_isthmuscingulate', 'ctx_lh_lateraloccipital', 'ctx_lh_lateralorbitofrontal', 
    'ctx_lh_lingual', 'ctx_lh_medialorbitofrontal', 'ctx_lh_middletemporal', 'ctx_lh_parahippocampal', 'ctx_lh_paracentral', 
    'ctx_lh_parsopercularis', 'ctx_lh_parsorbitalis', 'ctx_lh_parstriangularis', 'ctx_lh_pericalcarine', 'ctx_lh_postcentral', 
    'ctx_lh_posteriorcingulate', 'ctx_lh_precentral', 'ctx_lh_precuneus', 'ctx_lh_rostralanteriorcingulate', 'ctx_lh_rostralmiddlefrontal', 
    'ctx_lh_superiorfrontal', 'ctx_lh_superiorparietal', 'ctx_lh_superiortemporal', 'ctx_lh_supramarginal', 'ctx_lh_frontalpole', 
    'ctx_lh_temporalpole', 'ctx_lh_insula', 'ctx_rh_unknown', 'ctx_rh_bankssts', 'ctx_rh_caudalanteriorcingulate', 
    'ctx_rh_caudalmiddlefrontal', 'ctx_rh_cuneus', 'ctx_rh_entorhinal', 'ctx_rh_fusiform', 'ctx_rh_inferiorparietal', 
    'ctx_rh_inferiortemporal', 'ctx_rh_isthmuscingulate', 'ctx_rh_lateraloccipital', 'ctx_rh_lateralorbitofrontal', 
    'ctx_rh_lingual', 'ctx_rh_medialorbitofrontal', 'ctx_rh_middletemporal', 'ctx_rh_parahippocampal', 'ctx_rh_paracentral', 
    'ctx_rh_parsopercularis', 'ctx_rh_parsorbitalis', 'ctx_rh_parstriangularis', 'ctx_rh_pericalcarine', 'ctx_rh_postcentral', 
    'ctx_rh_posteriorcingulate', 'ctx_rh_precentral', 'ctx_rh_precuneus', 'ctx_rh_rostralanteriorcingulate', 'ctx_rh_rostralmiddlefrontal', 
    'ctx_rh_superiorfrontal', 'ctx_rh_superiorparietal', 'ctx_rh_superiortemporal', 'ctx_rh_supramarginal', 'ctx_rh_frontalpole', 
    'ctx_rh_temporalpole', 'ctx_rh_insula']

blood_flow_cols = ["BF_" + col for col in blood_flow_cols]

# ------------------------------ Cortical Thickness ROIs ------------------------------

cortical_thickness_ROIs = ['lh_bankssts_thickness', 'lh_caudalanteriorcingulate_thickness', 'lh_caudalmiddlefrontal_thickness', 
                           'lh_cuneus_thickness', 'lh_entorhinal_thickness', 'lh_fusiform_thickness', 'lh_inferiorparietal_thickness', 
                           'lh_inferiortemporal_thickness', 'lh_isthmuscingulate_thickness', 'lh_lateraloccipital_thickness', 
                           'lh_lateralorbitofrontal_thickness', 'lh_lingual_thickness', 'lh_medialorbitofrontal_thickness', 
                           'lh_middletemporal_thickness', 'lh_parahippocampal_thickness', 'lh_paracentral_thickness', 
                           'lh_parsopercularis_thickness', 'lh_parsorbitalis_thickness', 'lh_parstriangularis_thickness', 
                           'lh_pericalcarine_thickness', 'lh_postcentral_thickness', 'lh_posteriorcingulate_thickness', 
                           'lh_precentral_thickness', 'lh_precuneus_thickness', 'lh_rostralanteriorcingulate_thickness', 
                           'lh_rostralmiddlefrontal_thickness', 'lh_superiorfrontal_thickness', 'lh_superiorparietal_thickness', 
                           'lh_superiortemporal_thickness', 'lh_supramarginal_thickness', 'lh_frontalpole_thickness', 
                           'lh_temporalpole_thickness', 'lh_transversetemporal_thickness', 'lh_insula_thickness', 
                           'lh_MeanThickness_thickness', 'rh_bankssts_thickness', 'rh_caudalanteriorcingulate_thickness', 
                           'rh_caudalmiddlefrontal_thickness', 'rh_cuneus_thickness', 'rh_entorhinal_thickness', 'rh_fusiform_thickness', 
                           'rh_inferiorparietal_thickness', 'rh_inferiortemporal_thickness', 'rh_isthmuscingulate_thickness', 
                           'rh_lateraloccipital_thickness', 'rh_lateralorbitofrontal_thickness', 'rh_lingual_thickness', 
                           'rh_medialorbitofrontal_thickness', 'rh_middletemporal_thickness', 'rh_parahippocampal_thickness', 
                           'rh_paracentral_thickness', 'rh_parsopercularis_thickness', 'rh_parsorbitalis_thickness', 
                           'rh_parstriangularis_thickness', 'rh_pericalcarine_thickness', 'rh_postcentral_thickness', 
                           'rh_posteriorcingulate_thickness', 'rh_precentral_thickness', 'rh_precuneus_thickness', 
                           'rh_rostralanteriorcingulate_thickness', 'rh_rostralmiddlefrontal_thickness', 'rh_superiorfrontal_thickness', 
                           'rh_superiorparietal_thickness', 'rh_superiortemporal_thickness', 'rh_supramarginal_thickness', 
                           'rh_frontalpole_thickness', 'rh_temporalpole_thickness', 'rh_transversetemporal_thickness', 'rh_insula_thickness']

# ------------------------------ Resting State Functional MRI ------------------------------

in_network_resting_state = ['SM_x_SM', 'SM_lat_x_SM_lat', 'CO_x_CO', 'AUD_x_AUD', 'DMN_x_DMN', 'MEM_x_MEM', 'VIS_x_VIS', 
                            'FP_x_FP', 'SAL_x_SAL', 'SUBCort_x_SUBCort', 'VAN_x_VAN', 'DAN_x_DAN', 'CEREB_x_CEREB']

in_network_resting_state_labels = ["Somatomotor/sensorimotor", "Somatomotor lateral", "Cingulo-opercular", "Auditory", "Default mode network", "Memory", "Visual", 
                                       "Frontoparietal", "Salience", "Subcortical", "Ventral attention network", "Dorsal attention network", "Cerebellar"]