#!/usr/bin/env bash
species=$1

if [ -z ${species} ];then echo "A species parameter must be assigned! "; exit;fi
mkdir -p quantile_path

quantile_set=(0.2 0.4 0.6 0.8)
echo ${#quantile_set[@]}
echo ${quantile_set[@]} > quantile_path/${species}.log
mapfile -t quantile_len < <(Rscript postbraker/quantile_by_length/split_by_quantile.R  ${species}/${species}.genestat.detail ${quantile_set[@]})
echo ${quantile_len[@]} >> quantile_path/${species}.log

for((n=0;n<${#quantile_set[@]};n++));do
    if [ $n == 0 ];then 
       start=0
       end=${quantile_len[$n]}
       echo ${start} ${end}
       awk -F'\t' -v s=$start -v e=$end '$2 > s && $2 <= e{print $1}' ${species}/${species}.genestat.detail | awk -F '.' '{print $1}' > quantile_path/${species}.quantile${quantile_set[$n]}
       awk -F'\t' 'NR==FNR{a[$1]=1;next}a[$4]{print}' quantile_path/${species}.quantile${quantile_set[$n]} ${species}/${species}.longest.bed > quantile_path/${species}.quantile${quantile_set[$n]}.bed
    else
       b=`expr $n - 1`
       start=${quantile_len[$b]}
       end=${quantile_len[$n]}
       echo ${start} ${end}
       awk -F'\t' -v s=$start -v e=$end '$2 > s && $2 <= e{print $1}' ${species}/${species}.genestat.detail | awk -F '.' '{print $1}' > quantile_path/${species}.quantile${quantile_set[$n]}
       awk -F'\t' 'NR==FNR{a[$1]=1;next}a[$4]{print}' quantile_path/${species}.quantile${quantile_set[$n]} ${species}/${species}.longest.bed > quantile_path/${species}.quantile${quantile_set[$n]}.bed
    fi
    #echo ${quantile_set[n]} ${quantile_len[n]}
    #awk -F'\t' -v len=${quantile_len[n]} '$3{}'

    if [ $n == `expr ${#quantile_set[@]} - 1` ];then
       start=${quantile_len[$n]}
       end=1000000
       echo ${start} ${end}
       awk -F'\t' -v s=$start -v e=$end '$2 > s && $2 <= e{print $1}' ${species}/${species}.genestat.detail | awk -F '.' '{print $1}' > quantile_path/${species}.quantile1.0
       awk -F'\t' 'NR==FNR{a[$1]=1;next}a[$4]{print}' quantile_path/${species}.quantile1.0 ${species}/${species}.longest.bed > quantile_path/${species}.quantile1.0.bed
    fi
done 




