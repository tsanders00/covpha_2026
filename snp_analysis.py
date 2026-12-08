import os.path
from typing import List
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from Bio import SeqIO
from cyvcf2 import VCF
import sys

def find_unique_values(data, keys: List):
    """Finds unique values from a list of lists of dictionaries.

    Args:
    data: A list of lists of dictionaries.
    key: The keys to extract values from.

    Returns:A set of unique values.
    """

    unique_values = set()
    for inner_list in data:
        for dictionary in inner_list:
            if isinstance(dictionary, dict):
                for key in keys:
                    unique_values.update(dictionary[key])
    return unique_values

def parse_gbff(filename):
    """

    :param filename:
    :return:
    """
    records = SeqIO.parse(filename, "genbank")
    data = []
    for record in records:
        for feature in record.features:
            if feature.type == "CDS":
                bacteria = record.name
                feature_name = feature.type
                gene = feature.qualifiers.get("gene", [None])[0]
                protein_sequence = feature.qualifiers.get("translation", ["Unknown"])[0]
                start = feature.location.start
                end = feature.location.end
                strand = feature.location.strand
                locus = feature.qualifiers.get("locus_tag", ["Unknown"])[0]
                function = feature.qualifiers.get("product", ["Unknown"])[0]
                data.append([feature_name, gene, protein_sequence, start, end, strand, locus, function, bacteria])
    data = pd.DataFrame(data, columns=['feature', 'gene', 'protein_sequence', 'start', 'end', 'strand',
                                       'locus', 'function', 'contig'])
    return data

def parse_vcf(filename, variant_quality_threshold):
    """

    :param variant_quality_threshold:
    :param filename:
    :return:
    """
    vcf_file = VCF(filename)
    data = []
    n_removed_bc_filter = 0
    for variant in vcf_file:
        if variant.QUAL >= variant_quality_threshold:
            ref_alt = str(variant.REF + '/' + variant.ALT[0])
            start = variant.POS
            end = variant.end
            quality = variant.QUAL
            var_type = variant.var_type
            var_subtype = variant.var_subtype
            data.append([ref_alt, start, end, quality, var_type, var_subtype])
        else:
            n_removed_bc_filter += 1
    variant_df = pd.DataFrame(data, columns=['reference/alternation', 'start', 'end', 'quality', 'var_type',
                                             'var_subtype'])
    print(f'Number of variants removed due to quality filter: {n_removed_bc_filter}')
    return variant_df

def is_var_in_cds(vcf_df, gbff_df):
    """

    :param vcf_df:
    :param gbff_df:
    :return:
    """
    var_types = vcf_df['var_type'].unique()
    var_types_dict = {value: [] for value in var_types}
    none_count = 0
    snp_in_cds = 0
    for row in vcf_df.iterrows():
        start = row[1]['start']
        end = row[1]['end']
        for next_row in gbff_df.iterrows():
            if start >= next_row[1]['start'] and end <= next_row[1]['end']:
                snp_in_cds+=1
                if next_row[1]['gene'] is None:
                    none_count+=1
                    continue
                else:
                    var_types_dict[row[1]['var_type']].append(next_row[1]['gene'])

    #not_in_cds_percentage = ((len(vcf_df) - (sum(len(value) for value in var_types_dict.values() if isinstance(value, list))))/len(vcf_df))*100
    not_in_cds_percentage = ((len(vcf_df) - snp_in_cds)/len(vcf_df))*100
    print(f'Number of variants in CDS without gene name: {none_count}')
    print(f'Percentage of variants not in CDS: {not_in_cds_percentage} %')
    return [var_types_dict, not_in_cds_percentage]

def eval_variant_analysis_and_create_heatmap(gbff_file: str, vcf_file_list: List, variant_quality: int,
                                             save_path: str, fig_size: tuple, font_size: int):
    """

    :param font_size:
    :param fig_size:
    :param save_path:
    :param gbff_file:
    :param vcf_file_list:
    :param variant_quality:
    :return:
    """
    organism_name = gbff_file.split('/')[-1].split('.')[0]
    print(f'Running variant analysis for {organism_name}')
    gbff_df = parse_gbff(filename=gbff_file)
    vcf_files = []
    variants_list = []
    experiment_names = []
    for file in vcf_file_list:
        experiment_name = os.path.basename(file).split('.')[0]
        print(experiment_name)
        experiment_names.append(experiment_name)
        experiment_name += '_filtered_variants.csv'
        vcf_df = parse_vcf(filename=file, variant_quality_threshold=variant_quality)
        vcf_files.append(vcf_df)
        variants_list.append(is_var_in_cds(vcf_df=vcf_df, gbff_df=gbff_df))
        if os.path.exists(os.path.join(save_path, experiment_name)):
            continue
        else:
            vcf_df.to_csv(path_or_buf=os.path.join(save_path, experiment_name), sep=",")

    all_genes_list = find_unique_values(data=variants_list, keys=vcf_df['var_type'].unique())

    keys = vcf_df['var_type'].unique()
    # Create a DataFrame to store the presence of unique values
    df = pd.DataFrame(index=list(all_genes_list), columns=[f"Inner List {i+1}" for i in range(len(variants_list))])

    # Populate the DataFrame
    for i, inner_list in enumerate(variants_list):
        for value in all_genes_list:
            for dictionary in inner_list:
                if isinstance(dictionary, dict):
                    for key in keys:
                        if value in dictionary[key]:
                            df.loc[value, f"Inner List {i + 1}"] = 1
                            break
                        else:
                            df.loc[value, f"Inner List {i + 1}"] = 0

    for col in df.columns:
        try:
            df[col] = df[col].astype(float)
        except ValueError:
            print(f"Error converting column {col} to float. Non-numeric values found.")

    # Create the heatmap
    y_ticks = [count for count, element in enumerate(df.index)]
    y_ticks = [number + 0.5 for number in y_ticks]
    print(f'Number of genes with variants across all experiment variations: {len(y_ticks)}')
    y_tick_labels = [element for count, element in enumerate(df.index)]

    # write all gene names to extra file
    with open(file=os.path.join(save_path, 'gene_list.txt'), mode='w') as f:
        for index in y_tick_labels:
            f.write(f'{index}\n')

    # continue with plotting
    fig, ax = plt.subplots(figsize=fig_size)
    sns.heatmap(df, ax=ax, cmap='BuPu',annot=False, linewidths=0.1, vmin=0.5, vmax=1, linecolor='black', cbar=False)
    plt.xlabel("Treatment", fontsize=font_size)
    plt.ylabel("Gene", fontsize=font_size)
    ax.set_xticklabels(labels=experiment_names, fontsize=font_size)
    ax.tick_params(axis='x', labelrotation=45, width=0.5)
    ax.set_yticks(ticks=y_ticks)
    ax.set_yticklabels(labels=y_tick_labels, fontsize=font_size)
    ax.tick_params(axis='y', width=0.5)
    plt.tight_layout()
    plt.savefig(os.path.join(save_path, 'heatmap.png'), dpi=600)
    plt.cla()
    plt.clf()
    #
    # # further statistics
    # percentages_snp_not_in_cds = [variants_list[i][1] for i in range(0, len(variants_list))]
    # percentages_snp_not_in_cds_df = pd.DataFrame(data={'%':percentages_snp_not_in_cds, 'name':experiment_names},
    #                                              columns=['%', 'name'])
    # fig2, ax2 = plt.subplots(figsize=(8, 8))
    # sns.barplot(data=percentages_snp_not_in_cds_df, x='name', y='%', hue='name', ax=ax2, palette='Greens')
    # plt.xlabel("Treatment")
    # plt.ylabel("% of variants not in CDS")
    # ax2.tick_params(axis='x', labelrotation=45)
    # plt.tight_layout()
    # plt.savefig(os.path.join(save_path, 'barplot.png'), dpi=600)
    # plt.cla()
    # plt.clf()
    #
    # # create stacked barplot
    # all_data = []
    # for name, file in zip(experiment_names, vcf_files):
    #     counts = file.var_type.value_counts()
    #     counts.name = name  # This becomes the index/label
    #     all_data.append(counts)
    #
    # # 2. Combine into a "Wide" DataFrame
    # # This automatically handles missing types (e.g., if a file has no 'mnp')
    # barplot_df = pd.concat(all_data, axis=1).T.fillna(0)
    #
    # # Optional: Save the CSV
    # barplot_df.to_csv(os.path.join(save_path, 'stacked_barplot.csv'))
    #
    # # 3. Plotting
    # # In wide format, Pandas plots each column as a separate stack layer
    # barplot_df.plot(kind='bar', stacked=True, colormap='Greens_r', figsize=(10, 6))
    #
    # plt.xlabel('Treatment')
    # plt.ylabel('Count')
    # plt.legend(title='Variant Type')  # This fixes the "value" legend issue
    # plt.tight_layout()
    # plt.savefig(os.path.join(save_path, 'stacked_barplot.png'), dpi=600)
    # plt.close()

    df.columns = experiment_names
    return df

if __name__=='__main__':
    # resistent colonies only
    all_organism_dfs = []
    sys.stdout = open('snp_analysis_std_out.txt', 'w')
    # P_a
    # df_pa = eval_variant_analysis_and_create_heatmap(gbff_file='../P_a/Pa.gbff',
    #                                          vcf_file_list=['../P_a/freebayes_out/s50071_12-11P_R1_04_E07.vcf',
    #                                                         '../P_a/freebayes_out/s50071_12-11P_R5_04_F07.vcf',
    #                                                         '../P_a/freebayes_out/s50071_15-11P_R2_04_A07.vcf',
    #                                                         '../P_a/freebayes_out/s50071_17-11P_R2_04_B07.vcf',
    #                                                         '../P_a/freebayes_out/s50071_17-11P_R3_04_C07.vcf',
    #                                                         '../P_a/freebayes_out/s50071_17-11P_R4_04_D07.vcf'],
    #                                          variant_quality=30,
    #                                          save_path='../P_a/results',
    #                                          fig_size=(6, 16),
    #                                          font_size=6)
    # all_organism_dfs.append(df_pa)
    # S_m
    df_sm = eval_variant_analysis_and_create_heatmap(gbff_file='../S_m/S_marcescens.gbff',
                                             vcf_file_list=['../S_m/freebayes_out/Sm12_17-11P_R2_04_D08.vcf',
                                           '../S_m/freebayes_out/Sm12_23-12P_R8_04_E08.vcf',
                                           '../S_m/freebayes_out/Sm12_23-12P_R9_04_F08.vcf',
                                           '../S_m/freebayes_out/Sm12_23-12P_R10_04_B08.vcf',
                                            '../S_m/freebayes_out/Sm12_AMK_P_R1_04_E09.vcf',
                                            '../S_m/freebayes_out/Sm12_AMK_P_R2_04_F09.vcf',
                                            '../S_m/freebayes_out/Sm12_AMK_P_R3_04_G09.vcf',
                                            '../S_m/freebayes_out/Sm12_AMK_P_R4_04_D09.vcf',
                                            '../S_m/freebayes_out/Sm12_CL_P_R1_04_D10.vcf',
                                            '../S_m/freebayes_out/Sm12_CL_P_R2_04_E10.vcf',
                                            '../S_m/freebayes_out/Sm12_CL_P_R3_04_F10.vcf',
                                            '../S_m/freebayes_out/Sm12_CL_P_R5_04_G10.vcf',
                                            '../S_m/freebayes_out/Sm12_TGC_P_R1_04_H09.vcf',
                                            '../S_m/freebayes_out/Sm12_TGC_P_R2_04_A10.vcf',
                                            '../S_m/freebayes_out/Sm12_TGC_P_R3_04_H07.vcf',
                                            '../S_m/freebayes_out/Sm12_TGC_P_R4_04_G07.vcf',
                                            '../S_m/freebayes_out/Sm12_TGC_P_R5_04_A08.vcf',
                                            '../S_m/freebayes_out/Sm12_TGC_P_R6_04_C10.vcf'],
                                             variant_quality=30,
                                             save_path='../S_m/results/',
                                             fig_size=(12,46),
                                             font_size=5)
    all_organism_dfs.append(df_sm)
    #K_p
    # df_kp = eval_variant_analysis_and_create_heatmap(gbff_file='../K_p/KP12.gbff',
    #                                          vcf_file_list=['../K_p/freebayes_out/Kp12_8-12P_R1_04_B09.vcf',
    #                                        '../K_p/freebayes_out/Kp12_8-12P_R2_04_C08.vcf',
    #                                        '../K_p/freebayes_out/Kp12_8-12P_R4_04_A09.vcf',
    #                                        '../K_p/freebayes_out/Kp12_8-12P_R5_04_H08.vcf',
    #                                        '../K_p/freebayes_out/Kp12_9-12P_R2_04_G08.vcf'],
    #                                          variant_quality=30,
    #                                          save_path='../K_p/results',
    #                                          fig_size=(6, 12),
    #                                          font_size=6)
    # all_organism_dfs.append(df_kp)
    print("Working on combined data...")
    # Concatenate along the columns (axis=1). Fill NaN with 0 for genes not present in all organisms.
    combined_df = pd.concat(all_organism_dfs, axis=1).fillna(0)

    # Define a combined save path (ensure this directory exists)
    combined_save_path = '../combined_results'
    if not os.path.exists(combined_save_path):
        os.makedirs(combined_save_path)

    fig, ax = plt.subplots(figsize=(14, 38))  # Larger size for combined data
    sns.heatmap(combined_df, ax=ax, cmap='BuPu', annot=False, linewidths=0.1,
                vmin=0.5, vmax=1, linecolor='black', cbar=False)

    current_pos = 0
    for i, organism_df in enumerate(all_organism_dfs):
        current_pos += organism_df.shape[1]
        # Draw a line after each organism (except the last one)
        if i < len(all_organism_dfs) - 1:
            ax.axvline(x=current_pos, color='black', linewidth=8)

    plt.xlabel("Colonies", fontsize=8)
    plt.ylabel("Gene", fontsize=6)

    # Use column names or manual labels for x-axis
    ax.tick_params(axis='x', labelrotation=45, labelsize=8)
    ax.tick_params(axis='y', labelsize=6)

    plt.tight_layout()
    plt.savefig(os.path.join(combined_save_path, 'combined_heatmap.png'), dpi=600)
    plt.close()

    # --- START OF CATEGORY HEATMAP SECTION ---
    print("Extracting sequences and running eggNOG-mapper...")

    # 1. Get the list of unique genes that actually had variants
    # We only want genes present in our combined_df index
    mutated_genes = combined_df.index.tolist()

    # 2. Extract sequences from your dataframes
    # We combine the parsed GBFFs to find the sequences for these genes
    all_gbff_data = pd.concat([parse_gbff('../P_a/Pa.gbff'),
                               parse_gbff('../S_m/S_marcescens.gbff'),
                               parse_gbff('../K_p/KP12.gbff')])

    # Filter for mutated genes and drop duplicates
    mutated_seqs = all_gbff_data[all_gbff_data['gene'].isin(mutated_genes)].drop_duplicates('gene')

    # 3. Write FASTA file for eggNOG
    fasta_path = os.path.join(combined_save_path, "mutated_proteins.fasta")
    with open(fasta_path, "w") as f:
        for _, row in mutated_seqs.iterrows():
            if row['protein_sequence'] and row['protein_sequence'] != "Unknown":
                # Using gene name as ID (must match combined_df index)
                f.write(f">{row['gene']}\n{row['protein_sequence']}\n")

    # 4. Run eggNOG-mapper
    # This assumes 'emapper.py' is in your environment path
    out_prefix = os.path.join(combined_save_path, "eggnog_annot")
    # try:
    #     subprocess.run([
    #         "emapper.py", "-i", fasta_path, "-o", out_prefix,
    #         "-m", "diamond", "--cpu", "4", "--override"
    #     ], check=True)
    # except Exception as e:
    #     print(f"Error running eggNOG-mapper: {e}")

    # 5. Load Annotations and Map to Categories
    ann_file = out_prefix + ".emapper.annotations"
    if os.path.exists(ann_file):
        # Read annotation file (skipping commented header lines)
        ann_df = pd.read_csv(ann_file, sep='\t', comment='#', header=None)

        # Mapping: Gene Name (Col 0) -> COG Category (Col 6)
        # Note: In some emapper versions, COG is column 6 or 20.
        # If the heatmap is empty, check which column contains single letters like 'J', 'L', 'M'
        ann_map = dict(zip(ann_df[0], ann_df[6]))

        # Create the Category DataFrame
        cat_df = combined_df.copy()
        cat_df['COG'] = cat_df.index.map(lambda x: str(ann_map.get(x, 'S'))[0])  # Get first letter or 'S'

        # Group by Category and Sum hits
        cat_summary = cat_df.groupby('COG').sum()

        # --- NEW LOCAL-ZEROING & FILTERING LOGIC ---
        col_start = 0
        cogs_to_keep = set()

        # We iterate through each group to zero out non-consensus hits
        for i in range(len(all_organism_dfs)):
            num_cols = all_organism_dfs[i].shape[1]
            col_end = col_start + num_cols

            # 1. Get the slice for this group
            org_slice = cat_summary.iloc[:, col_start:col_end]

            # 2. Identify which COGs have < 2 treatments hit in THIS group
            # (org_slice > 0).sum(axis=1) counts how many columns in this group have hits
            group_counts = (org_slice > 0).sum(axis=1)
            cogs_below_threshold = group_counts[group_counts < 2].index

            # 3. SET TO ZERO: If a COG appears in < 2 treatments for this group,
            # we wipe the values for this specific group only.
            cat_summary.iloc[cat_summary.index.isin(cogs_below_threshold), col_start:col_end] = 0

            # 4. Remember which COGs survived in AT LEAST ONE group
            cogs_survived = group_counts[group_counts >= 2].index
            cogs_to_keep.update(cogs_survived)

            col_start = col_end

        # 5. Final Row Filter: Remove COGs that are now 0 across the entire experiment
        cat_summary = cat_summary.loc[list(cogs_to_keep)]

        # 6. Final Column Filter: Remove treatments that are now empty
        cat_summary = cat_summary.loc[:, (cat_summary.sum(axis=0) > 0)]

        # 7. Sync sm_dfs with surviving columns (Crucial for alignment)
        surviving_columns = cat_summary.columns.tolist()
        filtered_all_organism_dfs = []
        for df in all_organism_dfs:
            new_df = df[[col for col in df.columns if col in surviving_columns]]
            if not new_df.empty:
                filtered_all_organism_dfs.append(new_df)
        all_organism_dfs = filtered_all_organism_dfs
        # --------------------------------------------

        # Rename letters to full descriptions
        COG_NAMES = {
            'J': 'Translation/Ribosomes', 'K': 'Transcription', 'L': 'Replication/Repair',
            'D': 'Cell Cycle', 'V': 'Defense', 'T': 'Signal Transduction',
            'M': 'Cell Wall/Membrane', 'N': 'Cell Motility', 'U': 'Intracellular Trafficking',
            'O': 'Posttranslational Mod', 'C': 'Energy Production', 'G': 'Carbohydrate Metabolism',
            'E': 'Amino Acid Metabolism', 'F': 'Nucleotide Metabolism', 'H': 'Coenzyme Metabolism',
            'I': 'Lipid Metabolism', 'P': 'Inorganic Ion Metabolism', 'Q': 'Secondary Metabolites',
            'R': 'General Function Only', 'S': 'Function Unknown'
        }
        cat_summary.index = cat_summary.index.map(lambda x: COG_NAMES.get(x, f"Other ({x})"))

        # 6. Plot Category Heatmap
        fig, ax = plt.subplots(figsize=(12, 10))
        sns.heatmap(cat_summary, cmap='BuPu', annot=False, fmt='g', cbar_kws={'label': 'Number of mutated genes'})

        # 4. Remove X-tick labels
        ax.set_xticklabels([])
        plt.xlabel("")  # Remove "Treatment" label if desired

        # 5. Add separators and Organism Names above sections
        organism_labels = ['P. aeruginosa', 'S. marcescens', 'K. pneumoniae']
        current_pos = 0

        for i, organism_df in enumerate(all_organism_dfs):
            num_cols = organism_df.shape[1]
            start_pos = current_pos
            current_pos += num_cols

            # Center the text between start_pos and current_pos
            center = start_pos + (num_cols / 2)

            # Place text above the heatmap (transform=ax.get_xaxis_transform() places it in data coords on X,
            # but allows us to use coordinate 1.02 for "just above" the axis)
            ax.text(center, -0.2, organism_labels[i],
                    ha='center', va='bottom', fontweight='bold', fontsize=10)

            # Draw vertical lines (except after the last one)
            if i < len(all_organism_dfs) - 1:
                ax.axvline(x=current_pos, color='black', linewidth=2)

        #plt.title("Functional categories of mutated genes in phage cocktail resistant colonies",
        #          fontsize=14, pad=40)
        plt.xlabel("Colonies", fontsize=12)
        plt.ylabel("COG category", fontsize=12)
        #plt.xticks(rotation=45)
        plt.tight_layout()
        #plt.subplots_adjust(top=0.88)
        plt.savefig(os.path.join(combined_save_path, 'combined_category_heatmap_colonies.png'), dpi=600)
        plt.close()
        print("Category heatmap saved successfully.")
    else:
        print("Annotation file not found. Check eggNOG-mapper logs.")

    # SM resistent colonies + antibiotics
    sm_dfs = []
    # S_m colonies
    df_sm_colonies = eval_variant_analysis_and_create_heatmap(gbff_file='../S_m/S_marcescens.gbff',
                                                     vcf_file_list=[
                                                         '../S_m/freebayes_out/Sm12_17-11P_R2_04_D08.vcf',
                                                         '../S_m/freebayes_out/Sm12_23-12P_R8_04_E08.vcf',
                                                         '../S_m/freebayes_out/Sm12_23-12P_R9_04_F08.vcf',
                                                         '../S_m/freebayes_out/Sm12_23-12P_R10_04_B08.vcf'],
                                                     variant_quality=30,
                                                     save_path='../S_m/results/',
                                                     fig_size=(6, 15),
                                                     font_size=6)
    sm_dfs.append(df_sm_colonies)

    df_sm_colonies_amk = eval_variant_analysis_and_create_heatmap(gbff_file='../S_m/S_marcescens.gbff',
                                                              vcf_file_list=[
                                                                  '../S_m/freebayes_out/Sm12_AMK_P_R1_04_E09.vcf',
                                                                  '../S_m/freebayes_out/Sm12_AMK_P_R2_04_F09.vcf',
                                                                  '../S_m/freebayes_out/Sm12_AMK_P_R3_04_G09.vcf',
                                                                  '../S_m/freebayes_out/Sm12_AMK_P_R4_04_D09.vcf'],
                                                              variant_quality=30,
                                                              save_path='../S_m/results/',
                                                              fig_size=(6, 15),
                                                              font_size=6)
    sm_dfs.append(df_sm_colonies_amk)

    df_sm_colonies_tgc = eval_variant_analysis_and_create_heatmap(gbff_file='../S_m/S_marcescens.gbff',
                                                                  vcf_file_list=[
                                                                      '../S_m/freebayes_out/Sm12_TGC_P_R1_04_H09.vcf',
                                                                      '../S_m/freebayes_out/Sm12_TGC_P_R2_04_A10.vcf',
                                                                      '../S_m/freebayes_out/Sm12_TGC_P_R3_04_H07.vcf',
                                                                      '../S_m/freebayes_out/Sm12_TGC_P_R4_04_G07.vcf',
                                                                      '../S_m/freebayes_out/Sm12_TGC_P_R5_04_A08.vcf',
                                                                      '../S_m/freebayes_out/Sm12_TGC_P_R6_04_C10.vcf'],
                                                                  variant_quality=30,
                                                                  save_path='../S_m/results/',
                                                                  fig_size=(6, 15),
                                                                  font_size=6)
    sm_dfs.append(df_sm_colonies_tgc)

    df_sm_colonies_cl = eval_variant_analysis_and_create_heatmap(gbff_file='../S_m/S_marcescens.gbff',
                                                                  vcf_file_list=[
                                                                      '../S_m/freebayes_out/Sm12_CL_P_R1_04_D10.vcf',
                                                                      '../S_m/freebayes_out/Sm12_CL_P_R2_04_E10.vcf',
                                                                      '../S_m/freebayes_out/Sm12_CL_P_R3_04_F10.vcf',
                                                                      '../S_m/freebayes_out/Sm12_CL_P_R5_04_G10.vcf'],
                                                                  variant_quality=30,
                                                                  save_path='../S_m/results/',
                                                                  fig_size=(6, 15),
                                                                  font_size=6)
    sm_dfs.append(df_sm_colonies_cl)



    # Concatenate along the columns (axis=1). Fill NaN with 0 for genes not present in all organisms.
    combined_df = pd.concat(sm_dfs, axis=1).fillna(0)

    # Define a combined save path (ensure this directory exists)
    combined_save_path = '../combined_results'
    if not os.path.exists(combined_save_path):
        os.makedirs(combined_save_path)

    fig, ax = plt.subplots(figsize=(14, 38))  # Larger size for combined data
    sns.heatmap(combined_df, ax=ax, cmap='BuPu', annot=False, linewidths=0.1,
                vmin=0.5, vmax=1, linecolor='black', cbar=False)

    current_pos = 0
    for i, organism_df in enumerate(all_organism_dfs):
        current_pos += organism_df.shape[1]
        # Draw a line after each organism (except the last one)
        if i < len(all_organism_dfs) - 1:
            ax.axvline(x=current_pos, color='black', linewidth=8)

    plt.xlabel("Colonies", fontsize=8)
    plt.ylabel("Gene", fontsize=6)

    # Use column names or manual labels for x-axis
    ax.tick_params(axis='x', labelrotation=45, labelsize=8)
    ax.tick_params(axis='y', labelsize=6)

    plt.tight_layout()
    plt.savefig(os.path.join(combined_save_path, 'combined_heatmap_sm.png'), dpi=600)
    plt.close()

    # --- START OF CATEGORY HEATMAP SECTION ---
    print("Extracting sequences and running eggNOG-mapper...")

    # 1. Get the list of unique genes that actually had variants
    # We only want genes present in our combined_df index
    mutated_genes = combined_df.index.tolist()

    # 5. Load Annotations and Map to Categories
    ann_file = out_prefix + ".emapper.annotations"
    if os.path.exists(ann_file):
        # Read annotation file (skipping commented header lines)
        ann_df = pd.read_csv(ann_file, sep='\t', comment='#', header=None)

        # Mapping: Gene Name (Col 0) -> COG Category (Col 6)
        # Note: In some emapper versions, COG is column 6 or 20.
        # If the heatmap is empty, check which column contains single letters like 'J', 'L', 'M'
        ann_map = dict(zip(ann_df[0], ann_df[6]))

        # Create the Category DataFrame
        cat_df = combined_df.copy()
        cat_df['COG'] = cat_df.index.map(lambda x: str(ann_map.get(x, 'S'))[0])  # Get first letter or 'S'

        # Group by Category and Sum hits
        cat_summary = cat_df.groupby('COG').sum()

        # --- NEW LOCAL-ZEROING & FILTERING LOGIC ---
        col_start = 0
        cogs_to_keep = set()

        # We iterate through each group to zero out non-consensus hits
        for i in range(len(sm_dfs)):
            num_cols = sm_dfs[i].shape[1]
            col_end = col_start + num_cols

            # 1. Get the slice for this group
            org_slice = cat_summary.iloc[:, col_start:col_end]

            # 2. Identify which COGs have < 2 treatments hit in THIS group
            # (org_slice > 0).sum(axis=1) counts how many columns in this group have hits
            group_counts = (org_slice > 0).sum(axis=1)
            cogs_below_threshold = group_counts[group_counts < 2].index

            # 3. SET TO ZERO: If a COG appears in < 2 treatments for this group,
            # we wipe the values for this specific group only.
            cat_summary.iloc[cat_summary.index.isin(cogs_below_threshold), col_start:col_end] = 0

            # 4. Remember which COGs survived in AT LEAST ONE group
            cogs_survived = group_counts[group_counts >= 2].index
            cogs_to_keep.update(cogs_survived)

            col_start = col_end

        # 5. Final Row Filter: Remove COGs that are now 0 across the entire experiment
        cat_summary = cat_summary.loc[list(cogs_to_keep)]

        # 6. Final Column Filter: Remove treatments that are now empty
        cat_summary = cat_summary.loc[:, (cat_summary.sum(axis=0) > 0)]

        # 7. Sync sm_dfs with surviving columns (Crucial for alignment)
        surviving_columns = cat_summary.columns.tolist()
        filtered_sm_dfs = []
        for df in sm_dfs:
            new_df = df[[col for col in df.columns if col in surviving_columns]]
            if not new_df.empty:
                filtered_sm_dfs.append(new_df)
        sm_dfs = filtered_sm_dfs
        # --------------------------------------------

        # Rename letters to full descriptions
        COG_NAMES = {
            'J': 'Translation/Ribosomes', 'K': 'Transcription', 'L': 'Replication/Repair',
            'D': 'Cell Cycle', 'V': 'Defense', 'T': 'Signal Transduction',
            'M': 'Cell Wall/Membrane', 'N': 'Cell Motility', 'U': 'Intracellular Trafficking',
            'O': 'Posttranslational Mod', 'C': 'Energy Production', 'G': 'Carbohydrate Metabolism',
            'E': 'Amino Acid Metabolism', 'F': 'Nucleotide Metabolism', 'H': 'Coenzyme Metabolism',
            'I': 'Lipid Metabolism', 'P': 'Inorganic Ion Metabolism', 'Q': 'Secondary Metabolites',
            'R': 'General Function Only', 'S': 'Function Unknown'
        }
        cat_summary.index = cat_summary.index.map(lambda x: COG_NAMES.get(x, f"Other ({x})"))

        # 6. Plot Category Heatmap
        fig, ax = plt.subplots(figsize=(12, 10))
        sns.heatmap(cat_summary, cmap='BuPu', annot=False, fmt='g', cbar_kws={'label': 'Number of mutated genes'})

        # 4. Remove X-tick labels
        ax.set_xticklabels([])
        plt.xlabel("")  # Remove "Treatment" label if desired

        # 5. Add separators and Organism Names above sections
        organism_labels = ['S. marcescens', 'S. marcescens + AMK', 'S. marcescens + TGC', 'S. marcescens + CL']
        current_pos = 0

        for i, organism_df in enumerate(sm_dfs):
            num_cols = organism_df.shape[1]
            start_pos = current_pos
            current_pos += num_cols

            # Center the text between start_pos and current_pos
            center = start_pos + (num_cols / 2)

            # Place text above the heatmap (transform=ax.get_xaxis_transform() places it in data coords on X,
            # but allows us to use coordinate 1.02 for "just above" the axis)
            ax.text(center, -0.2, organism_labels[i],
                    ha='center', va='bottom', fontweight='bold', fontsize=10)

            # Draw vertical lines (except after the last one)
            if i < len(sm_dfs) - 1:
                ax.axvline(x=current_pos, color='black', linewidth=2)

        #plt.title("Functional categories of mutated genes in phage cocktail resistant colonies plus antibiotics combinations",
        #          fontsize=14, pad=40)
        plt.xlabel("Colonies", fontsize=12)
        plt.ylabel("COG category", fontsize=12)
        # plt.xticks(rotation=45)
        plt.tight_layout()
        #plt.subplots_adjust(top=0.88)
        plt.savefig(os.path.join(combined_save_path, 'combined_category_heatmap_sm_only.png'), dpi=600)
        plt.close()
        print("Category heatmap saved successfully.")
    else:
        print("Annotation file not found. Check eggNOG-mapper logs.")

    sys.stdout.close()