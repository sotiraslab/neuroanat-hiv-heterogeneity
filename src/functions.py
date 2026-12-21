# %%
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import plotly.express as px
from statsmodels.formula.api import glm
from statsmodels.stats.weightstats import ttest_ind
from statsmodels.stats.proportion import proportions_ztest
from scipy.stats import f_oneway, chi2_contingency
from pingouin import ancova
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
import math
import ggseg
import matplotlib

# ggseg 0.1 calls matplotlib.cm.get_cmap, which newer matplotlib versions removed
if not hasattr(matplotlib.cm, 'get_cmap'):
    matplotlib.cm.get_cmap = plt.get_cmap
plt.rcParams.update({'font.size': 7.5})

from src.ROIs import *

# %%
def fdr_correction(pvals):
    pvals = np.asarray(pvals, dtype=float)
    _, pvals_fdr, _, _ = multipletests(pvals, method='fdr_bh')
    pvals_fdr = np.atleast_1d(np.asarray(pvals_fdr, dtype=float))
    return np.round(pvals_fdr, 6)

def signif_stars(pval):
    if pval <= 0.0001:
        return "****"
    elif pval <= 0.001:
        return "***"
    elif pval <= 0.01:
        return "**"
    elif pval <= 0.05:
        return "*"
    else:
        return "ns"
    
def round_to_n_sf(x, n=2):
    """Round a number to n significant figures (for p-values)."""
    if pd.isna(x) or np.isnan(x):
        return np.nan
    if x == 0:
        return 0
    if x < 0.0001:
        return "<0.0001"
    rounded = round(x, -int(np.floor(np.log10(abs(x)))) + (n - 1))
    if rounded >= 1.0:
        rounded = 0.99
    return f"{rounded:g}"
    
def plot_ari(ari_filepath, save_path): # '../results/figures/ari_plot.png'
    ari_values = pd.read_csv(ari_filepath, sep='\t')
    ari_values = ari_values.values[0]
    k_values = np.array(range(2, 9))
    
    plt.plot(k_values, ari_values, linestyle='-', linewidth=0.8, color='b', label='ARI')
    plt.xlabel('Number of Clusters (k)', fontsize=10)
    plt.ylabel('Adjusted Rand Index (ARI)', fontsize=10)
    plt.title('HYDRA ARI', fontsize=12)
    plt.savefig(save_path, dpi=600)
    plt.savefig(save_path.replace('.png', '.eps'))
    plt.show()
# %% [markdown]
# #### Functions for loading data

# %%
def load_data(filepath):
    """
    Loads the de-identified longitudinal data: one row per participant visit.
    """
    data = pd.read_csv(filepath, float_precision='round_trip')
    print('Number of subjects in full dataset: {}'.format(len(data)))
    return data

def get_x_sectional(data):
    """
    Returns the cross-sectional data: the first visit of each participant.
    """
    data_sorted = data.sort_values(['days_since_first_visit'], kind='stable')
    x_sectional = data_sorted.drop_duplicates(subset='study_id', keep='first').reset_index(drop=True)
    print('Number of subjects in cross-sectional data: {}'.format(len(x_sectional)))
    return x_sectional

def load_cluster_data(x_sectional_df, clustering_assignment_df):

    """
    x_sectional_df should be the output of get_x_sectional()
    """
    
    patient_clusters = clustering_assignment_df.rename(columns={'participant_id': 'study_id'})
    patient_clusters['cluster_asgmt'] = clustering_assignment_df['assignment_3'] # for k=3 clusters
    patient_clusters = patient_clusters[['study_id', 'cluster_asgmt']]

    x_sectional_clusters = pd.merge(patient_clusters, x_sectional_df, on=['study_id'])

    cu = x_sectional_clusters[x_sectional_clusters['cluster_asgmt'] == -1]
    cluster_1 = x_sectional_clusters[x_sectional_clusters['cluster_asgmt'] == 1]
    cluster_2 = x_sectional_clusters[x_sectional_clusters['cluster_asgmt'] == 2]
    cluster_3 = x_sectional_clusters[x_sectional_clusters['cluster_asgmt'] == 3]
    ci = x_sectional_clusters[~(x_sectional_clusters['cluster_asgmt'] == -1)]

    print('Number of cognitively unimpaired (CU) subjects: {}'.format(len(cu))) 
    print('Number of HIV+ subjects: {}'.format(len(ci))) 
    print('Number of subjects in Cluster 1: {}'.format(len(cluster_1))) 
    print('Number of subjects in Cluster 2: {}'.format(len(cluster_2))) 
    print('Number of subjects in Cluster 3: {}'.format(len(cluster_3))) 

    return x_sectional_clusters, cu, ci, cluster_1, cluster_2, cluster_3

def load_longitudinal_data(x_sectional_clusters, data):
    # the longitudinal dataframe only includes subjects that have more than one visit.
    id_to_cluster_dict = {key: value for key, value in zip(x_sectional_clusters['study_id'], x_sectional_clusters['cluster_asgmt'])}
    
    duplicates_mask = data.duplicated(subset='study_id', keep=False)
    longitudinal = data[duplicates_mask].copy()
    longitudinal['cluster_asgmt'] = longitudinal['study_id'].map(id_to_cluster_dict)
    longitudinal = longitudinal.sort_values(by=['study_id', 'days_since_first_visit'])

    longitudinal['days_since_baseline'] = longitudinal.groupby('study_id')['days_since_first_visit'].transform(lambda x: x - x.min())
    longitudinal['months_since_baseline'] = longitudinal['days_since_baseline'] / 30.5
    longitudinal['years_since_baseline'] = longitudinal['days_since_baseline'] / 365.25
    longitudinal['baseline_age'] = longitudinal.groupby('study_id')['Age'].transform('first')

    return longitudinal

def load_dti_data(dirpath):
    """
    Takes in the folder of DTI CSV files and returns 4 separate dataframes for FA, MD, AD, and RD.
    """
    return tuple(pd.read_csv(f'{dirpath}/{measure}.csv', float_precision='round_trip')
                 for measure in ['fa', 'md', 'ad', 'rd'])


# %% [markdown]
# #### Stats helper functions

# %%
# --------- USE THIS FOR SUMMARY STATISTICS -----------

def summary_stats_mean(data, yvar):
    data = data.dropna(subset=[yvar])
    mean = round(np.mean(data[yvar]), 3)
    sd = round(np.std(data[yvar]), 3)
    return f"{mean} ({sd})"


def summary_stats_median(data, yvar, scale=1.0):
    data = data.dropna(subset=[yvar])
    median = round(np.median(data[yvar])*scale, 3)
    q1 = round(np.percentile(data[yvar]*scale, 25), 3)
    q3 = round(np.percentile(data[yvar]*scale, 75), 3)
    return f"{median} ({q1}, {q3})"


def summary_stats_category_count(data, yvar, category):
    """Return count and percent for a specific category value in column yvar.

    Format: "count (percent%)" with percent shown to 4 decimal places.
    """
    data = data.dropna(subset=[yvar])
    total = len(data)
    if total == 0:
        return f"0 (0.0000%)"
    count = int((data[yvar] == category).sum())
    percent = (count / total) * 100
    return f"{count} ({percent:.4f}%)"


# --------- USE THIS T-TEST FOR PAIRWISE CLUSTER COMPARISONS OF CONTINUOUS DEMOGRAPHICS -----------

def summary_stats_ttest(c1, c2, yvar): #yvar: age
    c1 = c1.dropna(subset=[yvar])
    c2 = c2.dropna(subset=[yvar])

    tstat, pval, df = ttest_ind(c1[yvar], c2[yvar], alternative='two-sided', usevar='unequal')
    return round(pval, 6)    

# --------- USE THIS TWO-PROP-Z-TEST FOR PAIRWISE CLUSTER COMPARISIONS OF CATEGORICAL DEMOGRAPHICS -----------

def summary_stats_zprop(c1, c2, yvar, category=None): #yvar: sex, race
    """
    Two-proportion z-test testing the counts in category (binary test)
    """
    c1 = c1.dropna(subset=[yvar])
    c2 = c2.dropna(subset=[yvar])
    if category is None:
        vc1 = c1[yvar].value_counts()
        vc2 = c2[yvar].value_counts()
        count1 = int(vc1.iloc[0]) if len(vc1) > 0 else 0
        count2 = int(vc2.iloc[0]) if len(vc2) > 0 else 0
    else:
        count1 = int((c1[yvar] == category).sum())
        count2 = int((c2[yvar] == category).sum())

    counts = np.array([count1, count2])
    nobs = np.array([len(c1[yvar]), len(c2[yvar])])

    z_stat, pval = proportions_ztest(counts, nobs)
    return round(pval, 6)


def _make_pairwise_zprop_for(category):
    """
    Return a pairwise function that matches the (a,b,yvar,label) signature but
    tests the provided category in the z-test.
    """
    def fn(a, b, yvar, _label=None):
        return summary_stats_zprop(a, b, yvar, category)
    return fn

# --------- USE THIS CHI-SQUARED TEST FOR GLOBAL COMPARISION OF CATEGORICAL DEMOGRAPHICS -----------

def summary_stats_chi2(c1, c2, c3, yvar): #yvar: age
    c1 = c1.dropna(subset=[yvar])
    c2 = c2.dropna(subset=[yvar])
    c3 = c3.dropna(subset=[yvar])

    contingency_table1 = pd.crosstab(c1[yvar], columns='count')
    contingency_table2 = pd.crosstab(c2[yvar], columns='count')
    contingency_table3 = pd.crosstab(c3[yvar], columns='count')

    combined_contingency_table = pd.concat([contingency_table1, contingency_table2, contingency_table3], axis=1)
    chi2, pval, _, _ = chi2_contingency(combined_contingency_table.values)
    return round(pval, 6) 

# --------- USE THIS ANOVA TEST FOR GLOBAL COMPARISION OF CONTINUOUS DEMOGRAPHICS -----------

def summary_stats_anova(c1, c2, c3, yvar): #yvar: age
    c1 = c1.dropna(subset=[yvar])
    c2 = c2.dropna(subset=[yvar])
    c3 = c3.dropna(subset=[yvar])

    F, pval = f_oneway(c1[yvar], c2[yvar], c3[yvar])
    return round(pval, 6)    

# ----- ANCOVA with continous covariates (Age) only -----

def cluster_ancova(data, yvar):
    result = ancova(data=data, dv=yvar, covar=['Age'], between='cluster_asgmt')
    p_col = 'p_unc' if 'p_unc' in result.columns else 'p-unc' # renamed in newer pingouin
    pval = result[p_col][0]
    return round(pval, 6)

def control_comparision(sample1, sample2, yvar): # for ROIs
        data = pd.concat([sample1, sample2], axis=0)
        data = data.dropna(subset=[yvar])
        model = glm(yvar + ' ~ C(hiv_status) + Age + C(Sex) + C(Race)', data=data).fit()
        return round(model.pvalues[f'C(hiv_status)[T.1.0]'], 8)

def pairwise_comparision(sample1, sample2, yvar, investigated_label): # for ROIs
        data = pd.concat([sample1, sample2], axis=0)
        data = data.dropna(subset=[yvar])
        model = glm(yvar + ' ~ C(cluster_asgmt) + Age + C(Sex) + C(Race)', data=data).fit()
        return round(model.pvalues[f'C(cluster_asgmt)[T.{investigated_label}]'], 8)

# %%
DEMOGRAPHIC_ROWS = [
    'Age, mean (SD), y',
    'Male Sex, No. (%)',
    'Female Sex, No. (%)',
    'Black/African American, No. (%)',
    'White/Caucasian, No. (%)',
    'Education, mean (SD), y']

COGNITIVE_ROWS = [
    'Learning',
    'Delayed recall/memory',
    'Executive function',
    'Psychomotor/processing speed',
    'Language',
    'Global Deficit Score (GDS)',
    'BDI'
    ]

CLINICAL_ROWS = [
    'CD4/CD8 ratio',
    'Recent CD4 count',
    'Nadir CD4 count',
    'Log of recent viral load',
    '% nonclassical monocytes (CD14\u207bCD16\u207a)',
    '% classical monocytes (CD14\u207aCD16\u207b)',
    'Plasma sCD14 (ng/mL)',
    'Hypertension, n/N (%)',
]

PWH_ONLY_ROWS = [i for i in CLINICAL_ROWS if i != 'BDI']

def apply_fdr_by_block(df, rows, columns):
    for col in columns:
        pvals = df.loc[rows, col].astype(float)
        corrected = fdr_correction(pvals.values)
        df.loc[rows, col] = corrected


# %%
def create_table_1(tbl, fdr_correct=True):
    
    '''
    Creates Table 1 in main manuscript.
    Ex. create_table_1(x_sectional_clusters)

    Demographic variables:
    - Pairwise comparisons (i.e. PWoH vs. PWH) for Age calculated using the statsmodels t-test		
    - Pairwise comparisons (i.e. PWoH vs. PWH) for Sex and Race calculated using the statsmodels 2-prop z test		

    Cognitive and clinical variables:
    - Pairwise comparisons (i.e. PWoH vs. PWH) calculated using a general linear model adjusting for age, sex, and race as covariates
    '''
    
    cu = tbl[tbl['cluster_asgmt'] == -1]
    ci = tbl[tbl['cluster_asgmt'] != -1]

    columns = [f'PWoH (n={len(cu)})', f'PWH (n={len(ci)})', 'P-value']
    indexes = DEMOGRAPHIC_ROWS + COGNITIVE_ROWS + CLINICAL_ROWS
    df = pd.DataFrame(index=indexes, columns=columns)

    row_specs = [
        # demographics
        ('Age, mean (SD), y', summary_stats_mean, 'Age', summary_stats_ttest),
        ('Male Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Male'), 'Sex', _make_pairwise_zprop_for('Male')),
        ('Female Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Female'), 'Sex', _make_pairwise_zprop_for('Female')),
        ('Black/African American, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Black/African American'), 'Race', _make_pairwise_zprop_for('Black/African American')),
        ('White/Caucasian, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'White'), 'Race', _make_pairwise_zprop_for('White')),
        ('Education, mean (SD), y', summary_stats_mean, 'Education_years', summary_stats_ttest),

        # cognition
        ('Learning', summary_stats_median, 'Learn_Z', control_comparision),
        ('Delayed recall/memory', summary_stats_median, 'Delay_Z', control_comparision),
        ('Executive function', summary_stats_median, 'EF_Z', control_comparision),
        ('Psychomotor/processing speed', summary_stats_median, 'PM_Z', control_comparision),
        ('Language', summary_stats_median, 'Lang_Z', control_comparision),
        ('Global Deficit Score (GDS)', summary_stats_median, 'GDS', control_comparision),

        # clinical
        ('CD4/CD8 ratio', summary_stats_median, 'CD4_CD8_ratio', control_comparision),
        ('Recent CD4 count', summary_stats_median, 'recent_cd4', control_comparision),
        ('Nadir CD4 count', summary_stats_median, 'nadir_cd4', control_comparision),
        ('Log of recent viral load', summary_stats_median, 'log_viral_load', control_comparision),
        ('BDI', summary_stats_median, 'BDI_Total', control_comparision),
    ]

    for row, summary_fn, yvar, test_fn in row_specs:
        if row in PWH_ONLY_ROWS:
            df.loc[row, columns[0]] = np.nan
            df.loc[row, columns[1]] = summary_fn(ci, yvar)
            df.loc[row, columns[2]] = np.nan
        else:
            df.loc[row, columns[0]] = summary_fn(cu, yvar)
            df.loc[row, columns[1]] = summary_fn(ci, yvar)
            df.loc[row, columns[2]] = test_fn(cu, ci, yvar)
            
    # Manually write p-values for rows computed by SC.
    external_summary_stats = {
        '% nonclassical monocytes (CD14\u207bCD16\u207a)': {'PWoH': np.nan, 'PWH': '7.0 (4.4, 11.3)', 'P-value': np.nan},
        '% classical monocytes (CD14\u207aCD16\u207b)': {'PWoH': np.nan, 'PWH': '87.7 (79.1, 88.9)', 'P-value': np.nan},
        'Plasma sCD14 (ng/mL)': {'PWoH': np.nan, 'PWH': '1671 (1329, 1991)', 'P-value': np.nan},
        'Hypertension, n/N (%)': {'PWoH': np.nan, 'PWH': '64/149 (42.9%)', 'P-value': np.nan},}

    for row, stats in external_summary_stats.items():
        df.loc[row, columns[0]] = stats['PWoH']
        df.loc[row, columns[1]] = stats['PWH']
        df.loc[row, columns[2]] = stats['P-value']

    if fdr_correct:
        apply_fdr_by_block(df, COGNITIVE_ROWS, ['P-value'])
        # apply_fdr_by_block(df, CLINICAL_ROWS, ['P-value']) # only BDI has a p-value
    
    for row in df.index:
        pval = df.loc[row, 'P-value']
        if pd.notna(pval):
            df.loc[row, 'P-value'] = round_to_n_sf(float(pval), n=2)

    return df.fillna('··').infer_objects(copy=False)

# %%
def create_table_2(tbl, fdr_correct=True):
    '''
    Creates Table 2 in main manuscript.
    Ex. create_table_2(x_sectional_clusters)

    Demographic variables:
    - Pairwise comparisons (i.e. S1 vs. S2, S1 vs. S3, S2 vs. S3) for Age calculated using the statsmodels t-test		
    - Pairwise comparisons (i.e. S1 vs. S2, S1 vs. S3, S2 vs. S3) for Sex and Race calculated using the statsmodels 2-prop z test		

    Cognitive and clinical variables:
    - Pairwise comparisons (i.e. S1 vs. S2, S1 vs. S3, S2 vs. S3) calculated using a general linear model adjusting for age, sex, and race as covariates
    '''
    ci = tbl[tbl['cluster_asgmt'] != -1]
    s1 = tbl[tbl['cluster_asgmt'] == 1]
    s2 = tbl[tbl['cluster_asgmt'] == 2]
    s3 = tbl[tbl['cluster_asgmt'] == 3]

    columns = [f'Subtype 1 (n={len(s1)})', f'Subtype 2 (n={len(s2)})', f'Subtype 3 (n={len(s3)})', 
               'Inter-subtype p-value (α=0.05)',
               'S1 vs. S2', 'S1 vs. S3', 'S2 vs. S3']

    indexes = DEMOGRAPHIC_ROWS + COGNITIVE_ROWS + CLINICAL_ROWS
    df = pd.DataFrame(index=indexes, columns=columns)

    row_specs = [
        # demographics
        ('Age, mean (SD), y', summary_stats_mean, 'Age', summary_stats_anova, summary_stats_ttest),
        ('Male Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Male'), 'Sex', summary_stats_chi2, _make_pairwise_zprop_for('Male')),
        ('Female Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Female'), 'Sex', summary_stats_chi2, _make_pairwise_zprop_for('Female')),
        ('Black/African American, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Black/African American'), 'Race', summary_stats_chi2, _make_pairwise_zprop_for('Black/African American')),
        ('White/Caucasian, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'White'), 'Race', summary_stats_chi2, _make_pairwise_zprop_for('White')),
        ('Education, mean (SD), y', summary_stats_mean, 'Education_years', summary_stats_anova, summary_stats_ttest),

        # cognition + clinical
        *[(row, summary_stats_median, yvar, cluster_ancova, pairwise_comparision)
            for row, yvar in [('Learning', 'Learn_Z'),
                              ('Delayed recall/memory', 'Delay_Z'),
                              ('Executive function', 'EF_Z'),
                              ('Psychomotor/processing speed', 'PM_Z'),
                              ('Language', 'Lang_Z'),
                              ('Global Deficit Score (GDS)', 'GDS'),
                              ('CD4/CD8 ratio', 'CD4_CD8_ratio'),
                              ('Recent CD4 count', 'recent_cd4'),
                              ('Nadir CD4 count', 'nadir_cd4'),
                              ('Log of recent viral load', 'log_viral_load'),
                              ('BDI', 'BDI_Total')]]
    ]

    for row, summary_fn, yvar, global_fn, pairwise_fn in row_specs:
        df.loc[row, columns[0]] = summary_fn(s1, yvar)
        df.loc[row, columns[1]] = summary_fn(s2, yvar)
        df.loc[row, columns[2]] = summary_fn(s3, yvar)
        
        if row in DEMOGRAPHIC_ROWS:
            df.loc[row, columns[4]] = pairwise_fn(s1, s2, yvar)
            df.loc[row, columns[5]] = pairwise_fn(s1, s3, yvar)
            df.loc[row, columns[6]] = pairwise_fn(s2, s3, yvar)
            df.loc[row, columns[3]] = global_fn(s1, s2, s3, yvar)
        else:
            df.loc[row, columns[4]] = pairwise_fn(s1, s2, yvar, '2')
            df.loc[row, columns[5]] = pairwise_fn(s1, s3, yvar, '3')
            df.loc[row, columns[6]] = pairwise_fn(s2, s3, yvar, '3')
            df.loc[row, columns[3]] = global_fn(ci, yvar)

    # Manually write p-values for rows computed by SC.
    external_clinical_rows = [
        '% nonclassical monocytes (CD14\u207bCD16\u207a)',
        '% classical monocytes (CD14\u207aCD16\u207b)',
        'Plasma sCD14 (ng/mL)',
        'Hypertension, n/N (%)',
    ]
    
    external_summary_stats = {
    '% nonclassical monocytes (CD14\u207bCD16\u207a)': {
        'S1': '5.4 (3.8, 9.0)', 'S2': '10.8 (5.6, 14.8)', 'S3': '7.7 (5.7, 11.6)'},
    '% classical monocytes (CD14\u207aCD16\u207b)': {
        'S1': '87.7 (80.5, 91.7)', 'S2': '81.3 (72.4, 89.0)', 'S3': '84.4 (79.4, 88.0)'},
    'Plasma sCD14 (ng/mL)': {
        'S1': '1550 (1170, 2003)', 'S2': '1919 (1458, 2284)', 'S3': '1669 (1263, 1979)'},
    'Hypertension, n/N (%)': {
        'S1': '17/48 (35.4%)', 'S2': '13/37 (35.1%)', 'S3': '34/64 (53.1%)'}
    }

    for row, stats in external_summary_stats.items():
        df.loc[row, columns[0]] = stats['S1']
        df.loc[row, columns[1]] = stats['S2']
        df.loc[row, columns[2]] = stats['S3']

    external_inter = [0.001834, 0.020506, 0.020451, 0.093575]
    external_s1_s2 = [0.003292, 0.006165, 0.005273, 0.978510]
    external_s1_s3 = [0.058021, 0.124319, 0.233512, 0.062562]
    external_s2_s3 = [0.055365, 0.170607, 0.052803, 0.080749]

    for i, row in enumerate(external_clinical_rows):
        df.loc[row, columns[3]] = external_inter[i]
        df.loc[row, columns[4]] = external_s1_s2[i]
        df.loc[row, columns[5]] = external_s1_s3[i]
        df.loc[row, columns[6]] = external_s2_s3[i]

    if fdr_correct:
        apply_fdr_by_block(df, COGNITIVE_ROWS, columns[3:])
        apply_fdr_by_block(df, CLINICAL_ROWS, columns[3:])
        
    for row in df.index:
        for col in columns[3:]:
            pval = df.loc[row, col]
            if pd.notna(pval):
                df.loc[row, col] = round_to_n_sf(float(pval), n=2)

    return df.fillna('··').infer_objects(copy=False)

# %%
def create_control_comparison_demo_table(tbl, fdr_correct=True):
    '''
    Creates table comparing each subtype to PWoH controls.
    Ex. create_control_comparison_demo_table(x_sectional_clusters)

    Demographic variables:
    - Pairwise comparisons (i.e. PWoH vs. S1) for Age calculated using the statsmodels t-test		
    - Pairwise comparisons (i.e. PWoH vs. S1) for Sex and Race calculated using the statsmodels 2-prop z test		

    Cognitive and clinical variables:
    - Pairwise comparisons (i.e. PWoH vs. S1) calculated using a general linear model adjusting for age, sex, and race as covariates
    '''
    cu = tbl[tbl['cluster_asgmt'] == -1]
    s1 = tbl[tbl['cluster_asgmt'] == 1]
    s2 = tbl[tbl['cluster_asgmt'] == 2]
    s3 = tbl[tbl['cluster_asgmt'] == 3]

    columns = [f'PWoH (n={len(cu)})',
               f'Subtype 1 (n={len(s1)})', f'Subtype 2 (n={len(s2)})', f'Subtype 3 (n={len(s3)})',
               'PWoH vs S1', 'PWoH vs S2', 'PWoH vs S3']

    indexes = DEMOGRAPHIC_ROWS + COGNITIVE_ROWS + CLINICAL_ROWS
    df = pd.DataFrame(index=indexes, columns=columns)

    row_specs = [
        # demographics
        ('Age, mean (SD), y', summary_stats_mean, 'Age', summary_stats_ttest),
        ('Male Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Male'), 'Sex', _make_pairwise_zprop_for('Male')),
        ('Female Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Female'), 'Sex', _make_pairwise_zprop_for('Female')),
        ('Black/African American, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Black/African American'), 'Race', _make_pairwise_zprop_for('Black/African American')),
        ('White/Caucasian, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'White'), 'Race', _make_pairwise_zprop_for('White')),
        ('Education, mean (SD), y', summary_stats_mean, 'Education_years', summary_stats_ttest),

        # cognition
        ('Learning', summary_stats_median, 'Learn_Z', control_comparision),
        ('Delayed recall/memory', summary_stats_median, 'Delay_Z', control_comparision),
        ('Executive function', summary_stats_median, 'EF_Z', control_comparision),
        ('Psychomotor/processing speed', summary_stats_median, 'PM_Z', control_comparision),
        ('Language', summary_stats_median, 'Lang_Z', control_comparision),
        ('Global Deficit Score (GDS)', summary_stats_median, 'GDS', control_comparision),
        ('BDI', summary_stats_median, 'BDI_Total', control_comparision),

        # clinical
        ('CD4/CD8 ratio', summary_stats_median, 'CD4_CD8_ratio', control_comparision),
        ('Recent CD4 count', summary_stats_median, 'recent_cd4', control_comparision),
        ('Nadir CD4 count', summary_stats_median, 'nadir_cd4', control_comparision),
        ('Log of recent viral load', summary_stats_median, 'log_viral_load', control_comparision),
    ]

    for row, summary_fn, yvar, test_fn in row_specs:
        if row in PWH_ONLY_ROWS:
            df.loc[row, columns[0]] = np.nan
            df.loc[row, columns[4]] = np.nan
            df.loc[row, columns[5]] = np.nan
            df.loc[row, columns[6]] = np.nan
        else:
            df.loc[row, columns[0]] = summary_fn(cu, yvar)
            df.loc[row, columns[4]] = test_fn(cu, s1, yvar)
            df.loc[row, columns[5]] = test_fn(cu, s2, yvar)
            df.loc[row, columns[6]] = test_fn(cu, s3, yvar)
            
        df.loc[row, columns[1]] = summary_fn(s1, yvar)
        df.loc[row, columns[2]] = summary_fn(s2, yvar)
        df.loc[row, columns[3]] = summary_fn(s3, yvar)
        
    # Manually write p-values for rows computed by SC.
    external_summary_stats = {
        '% nonclassical monocytes (CD14\u207bCD16\u207a)': {'PWoH': np.nan, 'S1': '5.4 (3.8, 9.0)', 'S2': '10.8 (5.6, 14.8)', 'S3': '7.7 (5.7, 11.6)'},
        '% classical monocytes (CD14\u207aCD16\u207b)': {'PWoH': np.nan, 'S1': '87.7 (80.5, 91.7)', 'S2': '81.3 (72.4, 89.0)', 'S3': '84.4 (79.4, 88.0)'},
        'Plasma sCD14 (ng/mL)': {'PWoH': np.nan, 'S1': '1550 (1170, 2003)', 'S2': '1919 (1458, 2284)', 'S3': '1669 (1263, 1979)'},
        'Hypertension, n/N (%)': {'PWoH': np.nan, 'S1': '17/48 (35.4%)', 'S2': '13/37 (35.1%)', 'S3': '34/64 (53.1%)'}}

    for row, stats in external_summary_stats.items():
        df.loc[row, columns[0]] = stats['PWoH']
        df.loc[row, columns[1]] = stats['S1']
        df.loc[row, columns[2]] = stats['S2']
        df.loc[row, columns[3]] = stats['S3']
        df.loc[row, columns[4]] = np.nan
        df.loc[row, columns[5]] = np.nan
        df.loc[row, columns[6]] = np.nan

    if fdr_correct:
        for col in columns[4:]:
            apply_fdr_by_block(df, COGNITIVE_ROWS, [col])
            # apply_fdr_by_block(df, CLINICAL_ROWS, [col])
            
    for row in df.index:
        for col in columns[4:]:
            pval = df.loc[row, col]
            if pd.notna(pval):
                df.loc[row, col] = round_to_n_sf(float(pval), n=2)

    return df.fillna('··').infer_objects(copy=False)

# %%
def create_cluster_table_demographics(tbl):
    """
    Creates a demographics-only cluster comparison table (used for DTI subset of participants).
    """

    cu = tbl[tbl['cluster_asgmt'] == -1]
    cluster_1 = tbl[tbl['cluster_asgmt'] == 1]
    cluster_2 = tbl[tbl['cluster_asgmt'] == 2]
    cluster_3 = tbl[tbl['cluster_asgmt'] == 3]
    ci = tbl[~(tbl['cluster_asgmt'] == -1)]
    
    columns = [f'PWoH (n={len(cu)})', f'PWH (n={len(ci)})', 
               f'Subtype 1 (n={len(cluster_1)})', f'Subtype 2 (n={len(cluster_2)})', f'Subtype 3 (n={len(cluster_3)})',
               'Inter-subtype p-value (α=0.05)', 'S1 vs. S2', 'S1 vs. S3', 'S2 vs. S3']

    indexes = ['Age, mean (SD), y', 'Male Sex, No. (%)', 'Female Sex, No. (%)', 
               'Black/African American, No. (%)', 'White/Caucasian, No. (%)', 'Education, mean (SD), y']
    
    df = pd.DataFrame(index=indexes, columns=columns)

    samples = [cu, ci, cluster_1, cluster_2, cluster_3]

    # row_specs: (row_label, summary_fn, yvar, global_fn, pairwise_fn)
    row_specs = [
        ('Age, mean (SD), y', summary_stats_mean, 'Age', summary_stats_anova, summary_stats_ttest),
        ('Male Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Male'), 'Sex', summary_stats_chi2, _make_pairwise_zprop_for('Male')),
        ('Female Sex, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Female'), 'Sex', summary_stats_chi2, _make_pairwise_zprop_for('Female')),
        ('Black/African American, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'Black/African American'), 'Race', summary_stats_chi2, _make_pairwise_zprop_for('Black/African American')),
        ('White/Caucasian, No. (%)', lambda d, y: summary_stats_category_count(d, y, 'White'), 'Race', summary_stats_chi2, _make_pairwise_zprop_for('White')),
        ('Education, mean (SD), y', summary_stats_mean, 'Education', summary_stats_anova, summary_stats_ttest),
    ]

    for row_pos, (_label, summary_fn, yvar, global_fn, pairwise_fn) in enumerate(row_specs):
        # summary stats for PWoH, PWH, S1, S2, S3
        for col_pos, sample in enumerate(samples):
            df.iat[row_pos, col_pos] = summary_fn(sample, yvar)

        # global comparison
        try:
            df.iat[row_pos, 5] = global_fn(cluster_1, cluster_2, cluster_3, yvar)
        except TypeError:
            df.iat[row_pos, 5] = global_fn(ci, yvar)

        # pairwise comparisons
        pairwise_specs = [(cluster_1, cluster_2), (cluster_1, cluster_3), (cluster_2, cluster_3)]
        for k, (a, b) in enumerate(pairwise_specs):
            try:
                df.iat[row_pos, 6 + k] = pairwise_fn(a, b, yvar)
            except TypeError:
                df.iat[row_pos, 6 + k] = pairwise_fn(a, b, yvar)

    df = df.fillna('NA').infer_objects(copy=False)
    return df


# %% [markdown]
# #### sMRI ROI ggseg functions

# %%
def plot_cohens_d_signif(sample1, 
                         sample2, 
                         investigated_effect, 
                         investigated_label, 
                         comparison_range=[-0.8, 1], 
                         figsize=(7,4), 
                         save_path=None):
    '''
    Example usage: plot_cohens_d_signif(cu, cluster_1, "hiv_status", 1)
    Example usage: plot_cohens_d_signif(cluster_2, cluster_3, "cluster_asgmt", 3)

    Cohens d is the difference between two means, divided by the pooled data's standard deviation.
    A large Cohen's d value indicates that the mean difference is large compared to the variability (noise)
    '''

    def calculate_cohens_d(sample1, sample2, roi_name):
        cohens_d = (np.mean(sample1[roi_name]) - np.mean(sample2[roi_name])) / (np.sqrt((np.std(sample1[roi_name])**2 + np.std(sample2[roi_name])**2) / 2))
        return cohens_d
    
    def sample_glm(sample1, sample2, yvar):
        data = pd.concat([sample1, sample2], axis=0)
        sanitized_yvar = yvar 
        if yvar[0].isdigit(): # ex. 3rd-Ventricle
            sanitized_yvar = '_' + sanitized_yvar
        sanitized_yvar = sanitized_yvar.replace('-', '_')
        if sanitized_yvar != yvar:
            data[sanitized_yvar] = data[yvar]
        
        formula = f"{sanitized_yvar} ~ C({investigated_effect}) + Age + C(Sex) + C(Race)"
        model = glm(formula, data=data).fit()
        return round(model.pvalues, 10)

    # -------------------------------------------------------------------
    # ----- create mapping between original and ggseg column names ------

    cortical_cols_lh = [col for col in cortical_ROIs if 'lh_' in col]
    cortical_cols_rh = [col for col in cortical_ROIs if 'rh_' in col]
    
    ggseg_cols_lh = [col.lower().replace('lh_','').replace('_volume','') + '_left' for col in cortical_cols_lh]
    ggseg_cols_rh = [col.lower().replace('rh_','').replace('_volume','') + '_right' for col in cortical_cols_rh]
    
    ggseg_to_orig = {}
    ggseg_to_orig.update(dict(zip(ggseg_cols_lh, cortical_cols_lh)))
    ggseg_to_orig.update(dict(zip(ggseg_cols_rh, cortical_cols_rh)))
    ggseg_to_orig.update(dict(zip(ggseg_subcortical_ROIs, shortened_subcortical_ROIs)))
    
    # ------------------------------------------------------------------
    # -------- calculate Cohen's d using original column names ---------

    cohens_d_dict = {}
    for ggseg_col, orig_col in ggseg_to_orig.items():
        cohens_d_dict[ggseg_col] = calculate_cohens_d(sample1, sample2, orig_col)

    # -------------------------------------------------------------------
    # ------------ create dictionary of pvalues for each roi ------------

    pvalues_dict = {}
    for ggseg_col, orig_col in ggseg_to_orig.items():
        pvalues_dict[ggseg_col] = sample_glm(sample1, sample2, orig_col)[f'C({investigated_effect})[T.{investigated_label}]']
        
    _, pvals_fdr, _, _ = multipletests(list(pvalues_dict.values()), method='fdr_bh')  
    pvalues_dict = dict(zip(pvalues_dict.keys(), pvals_fdr))

    # -------------------------------------------------------------------
    # ----- create dictionary of only significant cohen's d values ------

    cohens_d_signif = {}
    for key in cohens_d_dict:
        if pvalues_dict[key] <= 0.05:
            cohens_d_signif[key] = cohens_d_dict[key]
    
    # ------------------------------------------------------------------
    
    # if cohens_d_signif:
    #     print(f"[Min, Max] Cohen's d: {min(cohens_d_signif.values())}, {max(cohens_d_signif.values())}")
    
    saved_figs = []
    original_show = plt.show
    def intercept_and_save(*args, **kwargs):
        saved_figs.append(plt.gcf())

    plt.show = intercept_and_save
    try:
        ggseg.plot_dk(cohens_d_signif, cmap='Spectral', background='w', edgecolor='k', bordercolor='gray', vminmax=comparison_range, figsize=figsize, fontsize=12)
        if save_path and saved_figs:
            saved_figs[-1].savefig(f'{save_path}_cortical.png', dpi=600, bbox_inches='tight')
            saved_figs[-1].savefig(f'{save_path}_cortical.eps', format='eps', bbox_inches='tight')
        saved_figs.clear()

        ggseg.plot_aseg(cohens_d_signif, cmap='Spectral', background='w', edgecolor='k', bordercolor='gray', vminmax=comparison_range, figsize=figsize, fontsize=12)
        if save_path and saved_figs:
            saved_figs[-1].savefig(f'{save_path}_subcortical.png', dpi=600, bbox_inches='tight')
            saved_figs[-1].savefig(f'{save_path}_subcortical.eps', format='eps', bbox_inches='tight')
    finally:
        plt.show = original_show

# %%
def plot_ggseg_xsectional_control_comparisons(cu, ci, cluster_1, cluster_2, cluster_3, comparison_range=[-0.8,1], figsize=(7,4), save_path='../results/figures/sMRI/cross_sectional/control_comparisons_ggseg/'):
    print('Cross-sectional sMRI differences between PWoH and PWH:')
    plot_cohens_d_signif(cu, ci, "hiv_status", 1.0, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}cu_cs_ci')
    print('Cross-sectional sMRI differences between PWoH and Subtype 1:')
    plot_cohens_d_signif(cu, cluster_1, "cluster_asgmt", 1, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}cu_vs_s1')
    print('Cross-sectional sMRI differences between PWoH and Subtype 2:')
    plot_cohens_d_signif(cu, cluster_2, "cluster_asgmt", 2, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}cu_vs_s2')
    print('Cross-sectional sMRI differences between PWoH and Subtype 3:')
    plot_cohens_d_signif(cu, cluster_3, "cluster_asgmt", 3, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}cu_vs_s3')
    
def plot_ggseg_xsectional_pairwise_comparisons(cluster_1, cluster_2, cluster_3, comparison_range=[-1.0,1.6], figsize=(7,4), save_path='../results/figures/sMRI/cross_sectional/pairwise_comparisons_ggseg/'):
    print('Cross-sectional sMRI differences between Subtype 1 and Subtype 2:')
    plot_cohens_d_signif(cluster_1, cluster_2, "cluster_asgmt", 2, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}s1_vs_s2')
    print('Cross-sectional sMRI differences between Subtype 1 and Subtype 3:')
    plot_cohens_d_signif(cluster_1, cluster_3, "cluster_asgmt", 3, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}s1_vs_s3')
    print('Cross-sectional sMRI differences between Subtype 2 and Subtype 3:')
    plot_cohens_d_signif(cluster_2, cluster_3, "cluster_asgmt", 3, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path}s2_vs_s3')

# %% [markdown]
# #### Longitudinal

# %%
def format_longitudinal_time_intervals(df):
    '''
    Standardize longitudinal data by creating set intervals in between visits, measured by month (30 days).
    '''
    new_df = df.copy()
    new_df['time_passed'] = new_df.groupby('study_id')['days_since_first_visit'].transform(lambda x: x - x.min())
    new_df['time_passed'] = new_df['time_passed'].astype(float)
    new_df['time_passed'] = round(new_df['time_passed']/30)
    new_df['timepoint'] = 0
    new_df.loc[new_df['time_passed'] == 0, 'timepoint'] = 0

    for i in np.arange(0, 100, 6):
        new_df.loc[new_df['time_passed'].between(i+1, i+6), 'timepoint'] = (i/6)+1

    return new_df

# %%
def plot_longitudinal_diff(longitudinal, 
                           control_num, 
                           compare_num, 
                           investigated_effect='cluster_asgmt', 
                           figsize=(7,4),
                           save_path=None):
    '''
    Plots significant p-values in ggseg from mixed linear models comparing longitudinal trajectories between clusters.
    
    Age, sex, race, and cluster assignment are held as fixed effects,
    while participant-specific random intercepts are used as random effects.

    Mixed model equation: yvar ~ Age + Sex + Race + Cluster + Time + Time:Cluster + (1 | participant_id)
    '''
    # -------------------------------------------------------------------
    # ----- create mapping between original and ggseg column names ------
    
    cortical_cols_lh = [col for col in cortical_ROIs if 'lh_' in col]
    cortical_cols_rh = [col for col in cortical_ROIs if 'rh_' in col]
    
    ggseg_cols_lh = [col.lower().replace('lh_','').replace('_volume','') + '_left' for col in cortical_cols_lh]
    ggseg_cols_rh = [col.lower().replace('rh_','').replace('_volume','') + '_right' for col in cortical_cols_rh]
    
    ggseg_to_orig = {}
    ggseg_to_orig.update(dict(zip(ggseg_cols_lh, cortical_cols_lh)))
    ggseg_to_orig.update(dict(zip(ggseg_cols_rh, cortical_cols_rh)))
    ggseg_to_orig.update(dict(zip(ggseg_subcortical_ROIs, shortened_subcortical_ROIs)))

    # -------------------------------------------------------------------
    # ------------ calculate p-values for each ROI using LME ------------
    
    pvalues_dict = {}
    
    for ggseg_col, orig_col in ggseg_to_orig.items():
        long_df = longitudinal.copy()
        long_df = long_df.dropna(subset=[orig_col])
        long_df = format_longitudinal_time_intervals(long_df)  # timepoint is every 6 months
        long_df = long_df[(long_df[investigated_effect] == control_num) | (long_df[investigated_effect] == compare_num)]
        
        # statsmodels does not allow column names that start with a digit or contain hyphens
        sanitized_col = orig_col
        if orig_col[0].isdigit():  # ex. 3rd-Ventricle
            sanitized_col = '_' + sanitized_col
        sanitized_col = sanitized_col.replace('-', '_')
        # if we changed the name, create a copy of the column with the sanitized name
        if sanitized_col != orig_col:
            long_df[sanitized_col] = long_df[orig_col]
        
        formula = f'{sanitized_col} ~ months_since_baseline * C({investigated_effect}) + baseline_age + C(Sex) + C(Race) + C({investigated_effect})'
        model = sm.MixedLM.from_formula(formula=formula, groups='study_id', re_formula='1', data=long_df)
        
        result = model.fit()
        pvalues_dict[ggseg_col] = result.pvalues[f'months_since_baseline:C({investigated_effect})[T.{compare_num}]']
    
    # -------------------------------------------------------------------
    # ----- create dictionary of only significant p-values --------------
    
    _, pvals_fdr, _, _ = multipletests(list(pvalues_dict.values()), method='fdr_bh')    
    pvalues_dict = dict(zip(pvalues_dict.keys(), pvals_fdr))
    
    pval_signif = {}
    for key in pvalues_dict:
        if pvalues_dict[key] <= 0.05:
            pval_signif[key] = pvalues_dict[key]
            
    # -------------------------------------------------------------------
    
    saved_figs = []
    original_show = plt.show
    def intercept_and_save(*args, **kwargs):
        saved_figs.append(plt.gcf())

    plt.show = intercept_and_save
    try:
        ggseg.plot_dk(pval_signif, cmap='hot', background='w', edgecolor='k', bordercolor='gray', vminmax=[0, 0.05], figsize=figsize, fontsize=12)
        if save_path and saved_figs:
            saved_figs[-1].savefig(f'{save_path}_cortical.png', dpi=600, bbox_inches='tight')
            saved_figs[-1].savefig(f'{save_path}_cortical.eps', format='eps', bbox_inches='tight')
        saved_figs.clear()

        ggseg.plot_aseg(pval_signif, cmap='hot', background='w', edgecolor='k', bordercolor='gray', vminmax=[0, 0.05], figsize=figsize, fontsize=12)
        if save_path and saved_figs:
            saved_figs[-1].savefig(f'{save_path}_subcortical.png', dpi=600, bbox_inches='tight')
            saved_figs[-1].savefig(f'{save_path}_subcortical.eps', format='eps', bbox_inches='tight')
    finally:
        plt.show = original_show

# %%
def plot_ggseg_longitudinal_pairwise_comparisons(longitudinal_df, figsize=(7,4), save_path_prefix='../results/figures/sMRI/longitudinal/'):
    print('Longitudinal sMRI differences between Subtype 1 and Subtype 2:')
    plot_longitudinal_diff(longitudinal_df, control_num=1, compare_num=2, investigated_effect='cluster_asgmt', figsize=figsize, save_path=f'{save_path_prefix}s1_vs_s2.png')
    print('Longitudinal sMRI differences between Subtype 1 and Subtype 3:')
    plot_longitudinal_diff(longitudinal_df, control_num=1, compare_num=3, investigated_effect='cluster_asgmt', figsize=figsize, save_path=f'{save_path_prefix}s1_vs_s3.png')
    print('Longitudinal sMRI differences between Subtype 2 and Subtype 3:')
    plot_longitudinal_diff(longitudinal_df, control_num=2, compare_num=3, investigated_effect='cluster_asgmt', figsize=figsize, save_path=f'{save_path_prefix}s2_vs_s3.png')

# %%
def create_longitudinal_cognition_tables(longitudinal_df, fdr_corr=True):
    '''
    Compares longitudinal cognitive trajectories between clusters.
    Mixed model equation: yvar ~ months_since_baseline * C(cluster_asgmt) + baseline_age + C(Sex) + C(Race) + (1 | study_id)
    
    Returns:
    1. Cluster comparison table (PWoH vs each subtype)
    2. Pairwise cluster comparison table (S1 vs S2, S1 vs S3, S2 vs S3)
    '''
    long_df = longitudinal_df.copy()
    long_df = format_longitudinal_time_intervals(long_df)

    # ------------------- Table 1: PWoH vs each subtype ----------------------

    col_to_label = dict(zip(cognition_cols, cognition_labels))
    
    results_cu = []
    cluster_nums = [1, 2, 3]
    
    for cog_var in cognition_cols:
        row = {'Cognitive Domain': col_to_label[cog_var]}
        row['PWoH'] = 'Ref.'
        
        for cluster_num in cluster_nums:
            df_subset = long_df[long_df['cluster_asgmt'].isin([-1, cluster_num])].copy()
            df_subset = df_subset.dropna(subset=[cog_var])
            formula = f'{cog_var} ~ months_since_baseline * C(cluster_asgmt) + baseline_age + C(Sex) + C(Race)'
            model = sm.MixedLM.from_formula(formula=formula, groups='study_id', re_formula='1', data=df_subset)
            result = model.fit()
            param_name = f'months_since_baseline:C(cluster_asgmt)[T.{cluster_num}]'
            coef = result.params[param_name]
            pval = result.pvalues[param_name]
            row[f'PWoH vs. S{cluster_num}'] = (coef, pval)
        
        results_cu.append(row)
    
    if fdr_corr:
        for cluster_num in cluster_nums:
            pvals = [row[f'PWoH vs. S{cluster_num}'][1] for row in results_cu]
            _, pvals_fdr, _, _ = multipletests(pvals, method='fdr_bh')

            for row, pval_adj in zip(results_cu, pvals_fdr):
                coef = row[f'PWoH vs. S{cluster_num}'][0]
                row[f'PWoH vs. S{cluster_num}'] = (coef, pval_adj)
                
    df_cu = pd.DataFrame(results_cu)
    for cluster_num in cluster_nums:
        df_cu[f'PWoH vs. S{cluster_num}'] = df_cu[f'PWoH vs. S{cluster_num}'].apply(
            lambda x: f'{x[0]:.3f} ({x[1]:.3f})' if isinstance(x, tuple) else x
        )
        
    # ------------------- Table 2: Pairwise cluster comparisons -------------------
    
    results_pairwise = []
    comparisons = [(1, 2), (1, 3), (2, 3)]
    
    for cog_var in cognition_cols:
        row = {'Cognitive Domain': col_to_label[cog_var]}
        
        for control_num, compare_num in comparisons:
            df_subset = long_df[long_df['cluster_asgmt'].isin([control_num, compare_num])].copy()
            df_subset = df_subset.dropna(subset=[cog_var])
            formula = f'{cog_var} ~ months_since_baseline * C(cluster_asgmt) + baseline_age + C(Sex) + C(Race)'
            model = sm.MixedLM.from_formula(formula=formula, groups='study_id', re_formula='1', data=df_subset)
            result = model.fit()
            param_name = f'months_since_baseline:C(cluster_asgmt)[T.{compare_num}]'
            coef = result.params[param_name]
            pval = result.pvalues[param_name]
            row[f'S{control_num} vs. S{compare_num}'] = (coef, pval)
        
        results_pairwise.append(row)
        
    if fdr_corr:
        for control_num, compare_num in comparisons:
            pvals = [row[f'S{control_num} vs. S{compare_num}'][1] for row in results_pairwise]
            _, pvals_fdr, _, _ = multipletests(pvals, method='fdr_bh')
            
            for row, pval_adj in zip(results_pairwise, pvals_fdr):
                coef = row[f'S{control_num} vs. S{compare_num}'][0]
                row[f'S{control_num} vs. S{compare_num}'] = (coef, pval_adj)
    
    df_pairwise = pd.DataFrame(results_pairwise)
    for control_num, compare_num in comparisons:
        df_pairwise[f'S{control_num} vs. S{compare_num}'] = df_pairwise[f'S{control_num} vs. S{compare_num}'].apply(
            lambda x: f'{x[0]:.3f} ({x[1]:.3f})')
    
    return df_cu, df_pairwise

# %%
def create_longitudinal_participant_stats(longitudinal_df):
    
    longitudinal_df = longitudinal_df.copy()
    longitudinal_df = longitudinal_df.sort_values(['study_id', 'days_since_first_visit'])

    cu = longitudinal_df[longitudinal_df['cluster_asgmt'] == -1]
    cluster_1 = longitudinal_df[longitudinal_df['cluster_asgmt'] == 1]
    cluster_2 = longitudinal_df[longitudinal_df['cluster_asgmt'] == 2]
    cluster_3 = longitudinal_df[longitudinal_df['cluster_asgmt'] == 3]
    ci = longitudinal_df[~(longitudinal_df['cluster_asgmt'] == -1)]

    df_dict = {
        f'PWoH (n={cu["study_id"].nunique()})': cu,
        f'PWH (n={ci["study_id"].nunique()})': ci,
        f'Subtype 1 (n={cluster_1["study_id"].nunique()})': cluster_1,
        f'Subtype 2 (n={cluster_2["study_id"].nunique()})': cluster_2,
        f'Subtype 3 (n={cluster_3["study_id"].nunique()})': cluster_3,
    }

    results = {}

    for group_name, df in df_dict.items():
        stats = {}
        baseline = df.groupby('study_id').first()
        stats['Baseline age, y, mean (SD)'] = f"{baseline['Age'].mean():.2f} ({baseline['Age'].std():.2f})"
        stats['Range'] = f"{baseline['Age'].min():.2f} - {baseline['Age'].max():.2f}"

        last_visits = df.groupby('study_id').last()
        total_patients = last_visits.shape[0]
        impaired_count = (last_visits['GDS'] >= 0.5).sum()
        impaired_percentage = impaired_count / total_patients * 100
        stats['Cognitively impaired at last visit, n (%)'] = f"{impaired_count} ({impaired_percentage:.2f}%)"

        stats['Number of scans per patient, n (%)'] = ''
        scan_distribution = df['study_id'].value_counts().value_counts().sort_index()
        for num_scans, patient_count in scan_distribution.items():
            stats[str(num_scans)] = f"{patient_count} ({patient_count / total_patients * 100:.2f}%)"

        fl = df.groupby('study_id')['days_since_first_visit'].agg(['min', 'max'])
        fu_years = (fl['max'] - fl['min']) / 365.25
        stats['Years between first and last scan, mean (SD)'] = f"{fu_years.mean():.2f} ({fu_years.std():.2f})"
        stats['Range of years between scans'] = f"{fu_years.min():.2f} - {fu_years.max():.2f}"
        results[group_name] = stats

    results_df = pd.DataFrame(results).T

    scan_rows = sorted({k for s in results.values() for k in s if k.isdigit()}, key=int)
    row_order = (
        ['Baseline age, y, mean (SD)', 'Range',
         'Cognitively impaired at last visit, n (%)',
         'Number of scans per patient, n (%)']
        + scan_rows
        + ['Years between first and last scan, mean (SD)', 'Range of years between scans']
    )
    results_df = results_df[[r for r in row_order if r in results_df.columns]].T

    fl_all = longitudinal_df.groupby('study_id')['days_since_first_visit'].agg(['min', 'max'])
    fu_all = (fl_all['max'] - fl_all['min']) / 365.25
    n_scans = longitudinal_df.groupby('study_id').size()
    print(
        f"Longitudinal subset: n={fu_all.size} participants, {n_scans.sum()} scans "
        f"(median {n_scans.median():.0f} per participant). "
        f"Mean follow-up {fu_all.mean():.1f} years "
        f"(SD {fu_all.std():.1f}; range {fu_all.min():.1f}-{fu_all.max():.1f})."
    )

    return results_df

# %% [markdown]
# #### Cortical thickness

# %%
def plot_thickness_signif(sample1, 
                          sample2, 
                          investigated_effect, 
                          investigated_label, 
                          comparison_range=[-1.02, 1.64], 
                          figsize=(7,4), 
                          save_path=None):
    '''
    Example usage: plot_thickness_signif(cu, cluster_1, "hiv_status", 1)
    Example usage: plot_thickness_signif(cluster_2, cluster_3, "cluster_asgmt", 3)

    Cohens d is the difference between two means, divided by the pooled data's standard deviation.
    A large Cohen's d value indicates that the mean difference is large compared to the variability (noise)
    '''

    def calculate_cohens_d(sample1, sample2, roi_name):
        cohens_d = (np.mean(sample1[roi_name]) - np.mean(sample2[roi_name])) / (np.sqrt((np.std(sample1[roi_name])**2 + np.std(sample2[roi_name])**2) / 2))
        return cohens_d
    
    def sample_glm(sample1, sample2, yvar):
        data = pd.concat([sample1, sample2], axis=0)
        
        # statsmodels does not allow column names that start with a digit or contain hyphens
        sanitized_yvar = yvar 
        if yvar[0].isdigit():
            sanitized_yvar = '_' + sanitized_yvar
        sanitized_yvar = sanitized_yvar.replace('-', '_')
        if sanitized_yvar != yvar:
            data[sanitized_yvar] = data[yvar]
        
        formula = f"{sanitized_yvar} ~ C({investigated_effect}) + Age + C(Sex) + C(Race)"
        model = glm(formula, data=data).fit()
        return round(model.pvalues, 10)

    # -------------------------------------------------------------------
    # ----- create mapping between original and ggseg column names ------

    cortical_cols_lh = [col for col in cortical_thickness_ROIs if 'lh_' in col]
    cortical_cols_rh = [col for col in cortical_thickness_ROIs if 'rh_' in col]
    
    ggseg_cols_lh = [col.lower().replace('lh_','').replace('_thickness','') + '_left' for col in cortical_cols_lh]
    ggseg_cols_rh = [col.lower().replace('rh_','').replace('_thickness','') + '_right' for col in cortical_cols_rh]
    
    ggseg_to_orig = {}
    ggseg_to_orig.update(dict(zip(ggseg_cols_lh, cortical_cols_lh)))
    ggseg_to_orig.update(dict(zip(ggseg_cols_rh, cortical_cols_rh)))
    
    # ------------------------------------------------------------------
    # -------- calculate Cohen's d using original column names ---------

    cohens_d_dict = {}
    for ggseg_col, orig_col in ggseg_to_orig.items():
        cohens_d_dict[ggseg_col] = calculate_cohens_d(sample1, sample2, orig_col)

    # -------------------------------------------------------------------
    # ------------ create dictionary of pvalues for each roi ------------

    pvalues_dict = {}
    for ggseg_col, orig_col in ggseg_to_orig.items():
        pvalues_dict[ggseg_col] = sample_glm(sample1, sample2, orig_col)[f'C({investigated_effect})[T.{investigated_label}]']
        
    _, pvals_fdr, _, _ = multipletests(list(pvalues_dict.values()), method='fdr_bh')  
    pvalues_dict = dict(zip(pvalues_dict.keys(), pvals_fdr))

    # -------------------------------------------------------------------
    # ----- create dictionary of only significant cohen's d values ------

    cohens_d_signif = {}
    for key in cohens_d_dict:
        if pvalues_dict[key] <= 0.05:
            cohens_d_signif[key] = cohens_d_dict[key]
    
    # -------------------------------------------------------------------
    
    saved_figs = []
    original_show = plt.show
    def intercept_and_save(*args, **kwargs):
        saved_figs.append(plt.gcf())
    plt.show = intercept_and_save
    try:
        ggseg.plot_dk(cohens_d_signif, cmap='Spectral', background='w', edgecolor='k', bordercolor='gray', vminmax=comparison_range, figsize=figsize, fontsize=12)
        if save_path and saved_figs:
            saved_figs[-1].savefig(f'{save_path}_cortical.png', dpi=600, bbox_inches='tight')
            saved_figs[-1].savefig(f'{save_path}_cortical.eps', format='eps', bbox_inches='tight')
        saved_figs.clear()
    finally:
        plt.show = original_show

# %%
def plot_cort_thickness_control_comparisons(cu, ci, cluster_1, cluster_2, cluster_3, comparison_range=[-0.8,1], figsize=(7,4), save_path_prefix='../results/figures/cortical_thickness/'):
    print('Cross-sectional cortical thickness differences between PWoH and PWH:')
    plot_thickness_signif(cu, ci, "hiv_status", 1.0, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}cu_vs_ci.png')
    print('Cross-sectional cortical thickness differences between PWoH and Subtype 1:')
    plot_thickness_signif(cu, cluster_1, "cluster_asgmt", 1, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}cu_vs_s1.png')
    print('Cross-sectional cortical thickness differences between PWoH and Subtype 2:')
    plot_thickness_signif(cu, cluster_2, "cluster_asgmt", 2, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}cu_vs_s2.png')
    print('Cross-sectional cortical thickness differences between PWoH and Subtype 3:')
    plot_thickness_signif(cu, cluster_3, "cluster_asgmt", 3, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}cu_vs_s3.png')
    
def plot_cort_thickness_pairwise_comparisons(cluster_1, cluster_2, cluster_3, comparison_range=[-1.0,1.6], figsize=(7,4), save_path_prefix='../results/figures/cortical_thickness/'):
    print('Cross-sectional cortical thickness differences between Subtype 1 and Subtype 2:')
    plot_thickness_signif(cluster_1, cluster_2, "cluster_asgmt", 2, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}s1_vs_s2.png')
    print('Cross-sectional cortical thickness differences between Subtype 1 and Subtype 3:')
    plot_thickness_signif(cluster_1, cluster_3, "cluster_asgmt", 3, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}s1_vs_s3.png')
    print('Cross-sectional cortical thickness differences between Subtype 2 and Subtype 3:')
    plot_thickness_signif(cluster_2, cluster_3, "cluster_asgmt", 3, comparison_range=comparison_range, figsize=figsize, save_path=f'{save_path_prefix}s2_vs_s3.png')

# %%
def create_results_table(tbl, yvars, pval_stars=False):

    cu = tbl[tbl['cluster_asgmt'] == -1]
    s1 = tbl[tbl['cluster_asgmt'] == 1]
    s2 = tbl[tbl['cluster_asgmt'] == 2]
    s3 = tbl[tbl['cluster_asgmt'] == 3]
    ci = tbl[~(tbl['cluster_asgmt'] == -1)]

    columns = [f'PWoH (n={len(cu)})', f'PWH (n={len(ci)})', # 0, 1
               f'Subtype 1 (n={len(s1)})', f'Subtype 2 (n={len(s2)})', f'Subtype 3 (n={len(s3)})', # 2, 3, 4
               'PWoH vs. PWH', 'PWoH vs S1', 'PWoH vs S2', 'PWoH vs S3', # 5, 6, 7, 8
               'Inter-subtype p-value (α=0.05)', # 9
               'S1 vs. S2', 'S1 vs. S3', 'S2 vs. S3'] # 10, 11, 12
    
    df = pd.DataFrame(index=yvars, columns=columns)

    for yvar in yvars:
        df.at[yvar, columns[0]] = summary_stats_median(cu, yvar)
        df.at[yvar, columns[1]] = summary_stats_median(ci, yvar)
        df.at[yvar, columns[2]] = summary_stats_median(s1, yvar)
        df.at[yvar, columns[3]] = summary_stats_median(s2, yvar)
        df.at[yvar, columns[4]] = summary_stats_median(s3, yvar)

        df.at[yvar, columns[5]] = control_comparision(cu, ci, yvar)
        df.at[yvar, columns[6]] = control_comparision(cu, s1, yvar)
        df.at[yvar, columns[7]] = control_comparision(cu, s2, yvar)
        df.at[yvar, columns[8]] = control_comparision(cu, s3, yvar)

        df.at[yvar, columns[9]] = cluster_ancova(ci, yvar)

        df.at[yvar, columns[10]] = pairwise_comparision(s1, s2, yvar, 2)
        df.at[yvar, columns[11]] = pairwise_comparision(s1, s3, yvar, 3)
        df.at[yvar, columns[12]] = pairwise_comparision(s2, s3, yvar, 3)

    apply_fdr_by_block(df, yvars, columns[5:])
    # -----------------------

    if pval_stars:
        pval_columns = columns[5:]
        df[pval_columns] = df[pval_columns].apply(lambda col: col.map(signif_stars))
        
    for row in df.index:
        for col in columns[5:]:
            pval = df.loc[row, col]
            if pd.notna(pval):
                df.loc[row, col] = round_to_n_sf(float(pval), n=2)

    return df

# %% [markdown]
# #### DTI Functions

# %%
def make_dti_beta_radar_plot(tbl, filename):

    color_map = {
        'Control': '#C0C0C0',
        1: px.colors.qualitative.Plotly[0],
        2: px.colors.qualitative.Plotly[1],
        3: px.colors.qualitative.Plotly[2]
    }

    rename_dict = dict(zip(dti_ROIs, dti_ROIs_abbrev))
    covariates = ['Age', 'Sex', 'Race']

    tbl['Subtype'] = pd.Categorical(tbl['cluster_asgmt'], categories=[-1, 1, 2, 3], ordered=True)

    tbl['Sex'] = tbl['Sex'].astype('category')
    tbl['Race'] = tbl['Race'].astype('category')
    ci = tbl[~(tbl['Subtype'] == -1)]
    
    global_comparison_pvals = {roi: cluster_ancova(ci, roi) for roi in dti_ROIs} # global comparison across clusters
    corr_pvals = fdr_correction(list(global_comparison_pvals.values()))
    global_comparison_pvals = dict(zip(global_comparison_pvals.keys(), corr_pvals))

    beta_list = []

    for roi in dti_ROIs:
        formula = f"{roi} ~ {' + '.join(covariates)} + C(Subtype)"
        model = smf.ols(formula=formula, data=tbl).fit()
        coef = model.params.filter(like='C(Subtype)').values

        significance = signif_stars(global_comparison_pvals[roi])
        theta_name = f'{rename_dict[roi]} ({significance})'

        beta_list.append({'Subtype': 'Control', 'theta': theta_name, 'beta': 0})
        for i, beta in enumerate(coef):
            beta_list.append({'Subtype': i+1, 'theta': theta_name, 'beta': beta})

    betas = pd.DataFrame(beta_list)

    fig = px.line_polar(betas, r='beta', theta='theta', color='Subtype', line_close=True, color_discrete_map=color_map)
    fig.update_layout(width=1000, height=600)

    fig.write_image(f"../results/figures/DTI/radar_plots/{filename}.eps", format='eps')
    fig.write_image(f"../results/figures/DTI/radar_plots/{filename}.png", format='png', scale=600/96)

# %%
def convert_dti_csv_to_jhu_atlas(dti_df):

    base_cols = ["session_id", "Age", "Sex", "Race", "cluster_asgmt"]
    df = dti_df.copy()
    jhu_df = pd.DataFrame()
    jhu_df[base_cols] = df[base_cols]
    
    jhu_df["Forceps major"] = df["Forceps_Major"]
    jhu_df["Forceps minor"] = df["Forceps_Minor"]
    
    jhu_df["Corticospinal tract"] = df[["Cortico_Spinal_Tract_Left", "Cortico_Spinal_Tract_Right"]].mean(axis=1)
    jhu_df["Inferior fronto-occipital fasciculus"] = df[["Frontal_occipital_fasciculus_L", "Frontal_occipital_fasciculus_R"]].mean(axis=1)
    jhu_df["Inferior longitudinal fasciculus"] = df[["Inferior_Longitudinal_Fasciculus_L", "Inferior_Longitudinal_Fasciculus_R"]].mean(axis=1)
    jhu_df["Superior longitudinal fasciculus"] = df[["Superior_Longitudinal_Fasciculus_L", "Superior_Longitudinal_Fasciculus_R"]].mean(axis=1)
    jhu_df["Uncinate fasciculus"] = df[["Uncinate_Fasciculus_L", "Uncinate_Fasciculus_R"]].mean(axis=1)
    
    jhu_df["Cingulum (cingulate gyrus)"] = df[["Left_Cingulum", "Right_Cingulum"]].mean(axis=1)
    
    return jhu_df

# %%
def create_jhu_results_table(tbl, yvars, fdr_corr=True, pval_stars=True, scale=1.0): 

    '''
    Ex. create_jhu_results_table(fa_jhu, dti_ROIs)
    - use for combined ggsegJHU atlas data (output of convert_dti_csv_to_jhu_atlas)
    - works for FA, MD, AD, RD
    '''

    tbl = tbl.rename(columns=dict(zip(jhu_ROIs, jhu_ROIs_alias)))

    cu = tbl[tbl['cluster_asgmt'] == -1]
    cluster_1 = tbl[tbl['cluster_asgmt'] == 1]
    cluster_2 = tbl[tbl['cluster_asgmt'] == 2]
    cluster_3 = tbl[tbl['cluster_asgmt'] == 3]
    ci = tbl[~(tbl['cluster_asgmt'] == -1)]
    ci_marked = ci.copy()
    ci_marked.loc[:, 'cluster_asgmt'] = 99

    
    columns = [f'PWH (n={len(cu)}/184)', f'PWH (n={len(ci)}/366)', f'S1 (n={len(cluster_1)}/103)', f'S2 (n={len(cluster_2)}/93)', f'S3 (n={len(cluster_3)}/170)', 
              'Global comparison p-value (α=0.05)', 'CU vs. HIV+', 'CU vs. S1', 'CU vs. S2', 'CU vs. S3',
              'S1 vs. S2', 'S1 vs. S3', 'S2 vs. S3']
    df = pd.DataFrame(index=yvars, columns=columns)

    for yvar in yvars:
        df.at[yvar, columns[0]] = summary_stats_median(cu, yvar, scale=scale)
        df.at[yvar, columns[1]] = summary_stats_median(ci, yvar, scale=scale)
        df.at[yvar, columns[2]] = summary_stats_median(cluster_1, yvar, scale=scale)
        df.at[yvar, columns[3]] = summary_stats_median(cluster_2, yvar, scale=scale)
        df.at[yvar, columns[4]] = summary_stats_median(cluster_3, yvar, scale=scale)

        df.at[yvar, columns[5]] = cluster_ancova(ci, yvar) # global

        df.at[yvar, columns[6]] = pairwise_comparision(cu, ci_marked, yvar, 99) # CU vs. HIV+
        df.at[yvar, columns[7]] = pairwise_comparision(cu, cluster_1, yvar, 1)
        df.at[yvar, columns[8]] = pairwise_comparision(cu, cluster_2, yvar, 2)
        df.at[yvar, columns[9]] = pairwise_comparision(cu, cluster_3, yvar, 3)

        df.at[yvar, columns[10]] = pairwise_comparision(cluster_1, cluster_2, yvar, 2)
        df.at[yvar, columns[11]] = pairwise_comparision(cluster_1, cluster_3, yvar, 3)
        df.at[yvar, columns[12]] = pairwise_comparision(cluster_2, cluster_3, yvar, 3)

    if fdr_corr:
        pval_columns = columns[5:]
        for col in pval_columns:
            df.loc[:, col] = fdr_correction(np.array(df[col].values))

    if pval_stars:
        pval_columns = columns[5:]
        df[pval_columns] = df[pval_columns].apply(lambda col: col.map(signif_stars))

    df = df.rename(index=dict(zip(jhu_ROIs_alias, jhu_ROIs)))
    return df