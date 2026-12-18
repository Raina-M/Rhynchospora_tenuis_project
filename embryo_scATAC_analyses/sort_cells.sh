WD="/netscratch/dep_mercier/grp_marques/mzhang/Rtenuis_CO_calling/BD_scRNA/0_plots_for_MS_Fig_4g"

REC_em="/netscratch/dep_mercier/grp_marques/mzhang/Rtenuis_CO_calling/BD_scRNA/ref_embryo_10XATAC"
REC_en="/netscratch/dep_mercier/grp_marques/mzhang/Rtenuis_CO_calling/BD_scRNA/ref_endosperm_10XATAC"

PECP_em="/netscratch/dep_mercier/grp_marques/mzhang/Rtenuis_CO_calling/BD_scRNA/PECP3_embryo_10XATAC"
PECP_en="/netscratch/dep_mercier/grp_marques/mzhang/Rtenuis_CO_calling/BD_scRNA/PECP3_endosperm_10XATAC"

# Read the informaiton from sort_cells.R

# REC chr1:
# Peak positions: 0.3183183 0.4704705 
# Boundary (local minimum): 0.4214214
rec_chr1_bd=0.4214214
# REC chr2:
# Peak positions: 0.3603604 0.5125125 
# Boundary (local minimum): 0.4694695
rec_chr2_bd=0.4694695
# PECP3 chr1:
# Peak positions: 0.4574575 0.5995996 
# Boundary (local minimum): 0.5385385 
pecp_chr1_bd=0.5385385

# PECP3 chr2:
# Peak positions: 0.4684685 0.6146146 
# Boundary (local minimum): 0.5675676 
pecp_chr2_bd=0.5675676

##################################################
# Assign Cell Types for each cell
# Em - Embryo, En -Endosperm
# Extract AF for each cell type
##################################################

##### REC Embryo directory #####
awk '$2>=2000 {print $1}' $REC_em/switches.stats | while read barcode
do
  # ----- chr 1 -----#
  # calculate marker ratio
  chr1_ratio=`awk -v bc=$barcode '$1==bc {print $2/($2+$3)}' $REC_em/post_CO_analyses/allele_count_Cov_corrected_haps.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr1_ratio < $rec_chr1_bd" | bc -l)  ))
  then
    echo "$barcode from REC Embryo directory is actually an endosperm cell."
    # Note: $6/($4+$6) is hap1 AF because REC chr1_h1 and chr1_h2 was reversed
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$6/($4+$6)}' $REC_em/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EN_chr1_h1_AF.txt
  else
    echo "$barcode from REC Embryo directory is indeed an embryo cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$6/($4+$6)}' $REC_em/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EM_chr1_h1_AF.txt
  fi
  
  # ----- chr 2 -----#
  # calculate marker ratio
  chr2_ratio=`awk -v bc=$barcode '$1==bc {print $4/($4+$5)}' $REC_em/post_CO_analyses/allele_count_Cov_corrected_haps.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr2_ratio < $rec_chr2_bd" | bc -l)  ))
  then
    echo "$barcode from REC Embryo directory is actually an endosperm cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $REC_em/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EN_chr2_h1_AF.txt
  else
    echo "$barcode from REC Embryo directory is indeed an endosperm cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $REC_em/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EM_chr2_h1_AF.txt
  fi
done


##### REC Endosperm directory #####
awk '$2>=2000 {print $1}' $REC_en/switches.stats | while read barcode
do
  # ----- chr 1 -----#
  # calculate marker ratio
  chr1_ratio=`awk -v bc=$barcode '$1==bc {print $2/($2+$3)}' $REC_en/post_CO_analyses/allele_count_Cov_corrected_haps.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr1_ratio < $rec_chr1_bd" | bc -l)  ))
  then
    echo "$barcode from REC Endosperm directory is indeed an endosperm cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$6/($4+$6)}' $REC_en/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EN_chr1_h1_AF.txt
  else
    echo "$barcode from REC Endosperm directory is actually an embryo cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$6/($4+$6)}' $REC_en/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EM_chr1_h1_AF.txt
  fi
  
  # ----- chr 2 -----#
  # calculate marker ratio
  chr2_ratio=`awk -v bc=$barcode '$1==bc {print $4/($4+$5)}' $REC_en/post_CO_analyses/allele_count_Cov_corrected_haps.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr2_ratio < $rec_chr2_bd" | bc -l)  ))
  then
    echo "$barcode from REC Endosperm directory is indeed an endosperm cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $REC_en/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EN_chr2_h1_AF.txt
  else
    echo "$barcode from REC Endosperm directory is actually an embryo cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $REC_en/demultiplex/$barcode/input_corrected.txt >> $WD/REC_EM_chr2_h1_AF.txt
  fi
done



##### PECP Embryo directory #####
awk '$2>=2000 {print $1}' $PECP_em/switches.stats | while read barcode
do
  # ----- chr 1 -----#
  # calculate marker ratio
  chr1_ratio=`awk -v bc=$barcode '$1==bc {print $2/($2+$3)}' $PECP_em/post_CO_analyses/allele_count_Cov.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr1_ratio < $pecp_chr1_bd" | bc -l)  ))
  then
    echo "$barcode from PECP Embryo directory is indeed an embryo cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_em/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EM_chr1_h1_AF.txt
  else
    echo "$barcode from PECP Embryo directory is actually an endosperm cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_em/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EN_chr1_h1_AF.txt
  fi
  
  # ----- chr 2 -----#
  # calculate marker ratio
  chr2_ratio=`awk -v bc=$barcode '$1==bc {print $4/($4+$5)}' $PECP_em/post_CO_analyses/allele_count_Cov.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr2_ratio < $pecp_chr2_bd" | bc -l)  ))
  then
    echo "$barcode from PECP Embryo directory is indeed an embryo cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_em/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EM_chr2_h1_AF.txt
  else
    echo "$barcode from PECP Embryo directory is actually an endosperm cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_em/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EN_chr2_h1_AF.txt
  fi
done



##### PECP Endosperm directory #####
awk '$2>=2000 {print $1}' $PECP_en/switches.stats | while read barcode
do
  # ----- chr 1 -----#
  # calculate marker ratio
  chr1_ratio=`awk -v bc=$barcode '$1==bc {print $2/($2+$3)}' $PECP_en/post_CO_analyses/allele_count_Cov.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr1_ratio < $pecp_chr1_bd" | bc -l)  ))
  then
    echo "$barcode from PECP Endosperm directory is actually an embryo cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_en/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EM_chr1_h1_AF.txt
  else
    echo "$barcode from PECP Endosperm directory is indeed an endosperm cell."
    awk '$1==1 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_en/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EN_chr1_h1_AF.txt
  fi
  
  # ----- chr 2 -----#
  # calculate marker ratio
  chr2_ratio=`awk -v bc=$barcode '$1==bc {print $4/($4+$5)}' $PECP_en/post_CO_analyses/allele_count_Cov.txt`
  
  # assign cell type identity based on the boundary above
  if (( $(echo "$chr2_ratio < $pecp_chr2_bd" | bc -l)  ))
  then
    echo "$barcode from PECP Endosperm directory is actually an embryo cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_en/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EM_chr2_h1_AF.txt
  else
    echo "$barcode from PECP Endosperm directory is indeed an endosperm cell."
    awk '$1==2 && ($4!=0 || $6!=0) {print $2"\t"$4/($4+$6)}' $PECP_en/demultiplex/$barcode/input_corrected.txt >> $WD/PECP_EN_chr2_h1_AF.txt
  fi
done



