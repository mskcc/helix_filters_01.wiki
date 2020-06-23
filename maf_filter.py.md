<h1>maf_filter.py</h1>


<h3>Inputs:</h3>


<p>
input_file = sys.argv[1] Input maf file
</p>
<p>
roslin_version_string = sys.argv[2]
</p>
<p>
is_impact = True if sys.argv[3]=='True' else False
</p>
<p>
analyst_file = sys.argv[4] Output file name
</p>
<p>
portal_file = sys.argv[5] Output file name
</p>
<h3>Outputs:</h3>


<p>
Generates two output files, <strong>analyst_file</strong> and <strong>portal_file</strong>, file names taken from command line arguments 
</p>
<p>
<strong>Differences in output files:</strong> 
</p>
<p>
<strong>Headers:</strong>
</p>
<p>
# The analyst MAF needs all the same columns as the input MAF (from vcf2maf, ngs-filters, etc.)
</p>
<p>
analyst_header = '\t'.join(header) + '\n'
</p>
<p>
# The portal MAF can be minimized since Genome Nexus re-annotates it when HGVSp_Short column is missing
</p>
<p>
header[header.index('HGVSp_Short')] = 'Amino_Acid_Change' #replace 'HGVSp_Short' -> 'Amino_Acid_Change'
</p>
<p>
portal_header = '\t'.join(header[0:45]) + '\n'
</p>
<p>
<strong>Variants:</strong>
</p>
<p>
The portal file includes fill-out lines and skips silent muts, genes without Entrez IDs, and intronic events
</p>
<h3>Filters summary:</h3>


<p>
Keep a variant if
</p>
<p>
filter column is ‘PASS’ or 'common_variant' or (is_impact and only_ccs_filters) and not reported uniquely by Pindel
</p>
<p>
and not MuTect-Rescue event unless it is_impact (IMPACT/HemePACT projects)
</p>
<p>
and not splice region variants in non-coding genes
</p>
<p>
and not splice region variants that are >3bp into introns
</p>
<p>
and 
</p>
<p>
(consequence column matches one of these
</p>
<p>
['missense_','stop_','frameshift_','splice_','inframe_','protein_altering_','start_','synonymous_','coding_sequence_','transcript_','exon_','initiator_codon_','disruptive_inframe_','conservative_missense_','rare_amino_acid_','mature_miRNA_','TFBS_']
</p>
<p>
or
</p>
<p>
variant is on 'TERT' gene and position 1295141 between 1295340
</p>
<p>
)
</p>
<p>
and not (is_impact and Chromosome == 'MT')
</p>
<p>
tad ←  't_alt_count'
</p>
<p>
tdp ←  't_depth'
</p>
<p>
if tdp &lt; 20 or 
</p>
<p>
   tad &lt; 8 or 
</p>
<p>
   tumor_vaf &lt; 0.02 or 
</p>
<p>
   (line[hotspot_col] == 'FALSE' and (tad &lt; 10 or tumor_vaf &lt; 0.05)):
</p>
<p>
                    
</p>
<p>
and if is_impact:
</p>
<p>
                        filter out
</p>
<p>
       else:
</p>
<p>
                        if line[filter_col] == 'PASS':line[filter_col] = "dmp_filter"
</p>
<p>
                        else                                  :line[filter_col]+= ";dmp_filter"
</p>
<h3>Filters detailed:</h3>


<p>
#1   Identify if the variant is removed by one or more ccs filters and nothing else
</p>
<p>
        only_ccs_filters = True
</p>
<p>
        filters = re.split(';|,', line[filter_col])
</p>
<p>
        for filter in filters:
</p>
<p>
            if filter != "mq55" and filter != "nm2" and filter != "asb" and filter != "nad3":
</p>
<p>
                only_ccs_filters = False
</p>
<p>
                break
</p>
<p>
#2   
</p>
<p>
Skip any that failed false-positive filters, except common_variant 
</p>
<p>
Skip all events reported uniquely by Pindel
</p>
<p>
A variant is removed if it doesn’t satisfy this condition and kept if it doesn’t fail in the following conditions
</p>
<p>
(
</p>
<p>
line[filter_col] == 'PASS' or 
</p>
<p>
line[filter_col] == 'common_variant' or 
</p>
<p>
(is_impact and only_ccs_filters)
</p>
<p>
) 
</p>
<p>
and line[set_col] != 'Pindel': &lt;- Skip all events reported uniquely by Pindel
</p>
<p>

     Skip MuTect-Rescue events for all but IMPACT/HemePACT projects
</p>
<p>

                if line[set_col] == 'MuTect-Rescue' and not is_impact
</p>
<p>

          continue
</p>
<p>

    Skip splice region variants in non-coding genes, 
</p>
<p>

    Skip splice region variants that are >3bp into introns
</p>
<p>

                splice_dist = 0
</p>
<p>

                if re.match(r'splice_region_variant', line[csq_col]) is not None:
</p>
<p>

                    if re.search(r'non_coding_', line[csq_col]) is not None:
</p>
<p>

                        continue
</p>
<p>

                    # Parse the complex HGVSc format to determine the distance from the splice junction
</p>
<p>

                    m = re.match(r'[nc]\.\d+[-+](\d+)_\d+[-+](\d+)|[nc]\.\d+[-+](\d+)', line[hgvsc_col])
</p>
<p>

                    if m is not None:
</p>
<p>

                        # For indels, use the closest distance to the nearby splice junction
</p>
<p>

                        splice_dist = min(int(d) for d in [x for x in m.group(1,2,3) if x is not None])
</p>
<p>

                        if splice_dist > 3:
</p>
<p>

                            Continue
</p>
<p>

    Skip all non-coding events except interesting ones like TERT promoter mutations
</p>
<p>

                csq_keep = ['missense_', 'stop_', 'frameshift_', 'splice_', 'inframe_', 'protein_altering_', 'start_', 'synonymous_', 'coding_sequence_', 'transcript_', 'exon_', 'initiator_codon_', 'disruptive_inframe_', 'conservative_missense_', 'rare_amino_acid_', 'mature_miRNA_', 'TFBS_']
</p>
<p>

                if 
</p>
<p>

                  re.match(r'|'.join(csq_keep), line[csq_col]) is not None or # if variant matches one of those in the csq_keep list
</p>
<p>

                  (line[gene_col] == <strong>'TERT'</strong> and int(line[pos_col]) >= <strong>1295141</strong> and int(line[pos_col]) &lt;= <strong>1295340</strong>):
</p>
<p>

                    # Skip reporting MT muts in IMPACT, 
</p>
<p>

                    # and apply the DMP's depth/allele-count/VAF cutoffs as hard filters in IMPACT, 
</p>
<p>

                    # and soft filters in non-IMPACT
</p>
<p>

                    if is_impact and line[chrom_col] == 'MT':
</p>
<p>

                        continue
</p>
<p>

            tad ←  't_alt_count'
</p>
<p>

        tdp ←  't_depth'
</p>
<p>

                    tumor_vaf = float(tad) / float(tdp) if tdp != 0 else 0
</p>
<p>

                    if tdp &lt; <strong>20</strong> or tad &lt;<strong> 8</strong> or 
</p>
<p>

                       tumor_vaf &lt;<strong> 0.02</strong> or 
</p>
<p>

                       (line[hotspot_col] == <strong>'FALSE'</strong> and (tad &lt; 10 or tumor_vaf &lt; 0.05)):
</p>
<p>

                        if is_impact:
</p>
<p>

                            continue
</p>
<p>

                        else:
</p>
<p>

                            line[filter_col] = "dmp_filter" if line[filter_col] == 'PASS' else line[filter_col] + ";dmp_filter"
</p>
<p>

                    # The portal also skips silent muts, genes without Entrez IDs, and intronic events
</p>
<p>

                    if re.match(r'synonymous_|stop_retained_', line[csq_col]) is None and 
</p>
<p>

                       line[entrez_id_col] != 0 and 
</p>
<p>

                       splice_dist &lt;= 2:
</p>
<p>

                        dict_portal_kept.setdefault(key, []).append('\t'.join(line[0:45]))
</p>
<p>

                        dict_analyst_kept.setdefault(key, []).append('\t'.join(line))
</p>
<p>

                    # tag this events in analysis maf as "skipped_by_portal" in column "Mutation_Status"
</p>
<p>

                    else:
</p>
<p>

                        line[mut_status_col] = "skipped_by_portal"
</p>
<p>

                        dict_analyst_kept.setdefault(key, []).append('\t'.join(line))
</p>