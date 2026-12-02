#!/bin/bash
# The 16 changed READ fills (changed/dep*.list), old and new, each with 1 kb of its own flanks on both sides, searched in whole assemblies:
# both deposited haplotypes, hifiasm 0.25 Hi-C hap1 and hap2, HiCanu (minimap2 -cx asm20). A fill whose flanked sequence lies in an
# assembly at NM 0, full length, is a sequence some assembly of the animal holds. usage: setsid nohup bash lr_d05_whole.sh > whole.log 2>&1 &
set -uo pipefail
G=/home/toki/gof; N=$G/lr_all_d05
T1=/home/toki/Sicista2026/reference/GCA_982266845.1_mSicTri.1_genomic.fna
T2=/home/toki/Sicista2026/demog/genomes/tri_hap2.fna
export LC_ALL=C TMPDIR=$N/tmp PATH=/home/toki/miniforge3/envs/sinederella/bin:$PATH
cd "$N/changed" || exit 1
: > q.fa
for d in dep1 dep2; do
	if [ $d = dep1 ]; then GT=$T1; else GT=$T2; fi
	awk -F'\t' -v d=$d 'FILENAME==ARGV[1]{ if(FNR>1){ c[$1]=$2; s[$1]=$3; e[$1]=$4 }; next } { print $2 "\t" c[$2] "\t" s[$2] "\t" e[$2] }' ../$d.gaps.tsv $d.list > $d.pos
	while IFS=$'\t' read -r g c s e; do
		L=$(samtools faidx "$GT" "$c:$((s-1000))-$((s-1))" | awk '!/^>/{printf "%s", toupper($0)}')
		R=$(samtools faidx "$GT" "$c:$((e+1))-$((e+1000))" | awk '!/^>/{printf "%s", toupper($0)}')
		awk -v d=$d -v g=$g -v L="$L" -v R="$R" '/^>/{ split(substr($1,2),h,"|"); k=(h[2]==g); v=h[3]; next } k{ print ">" d "|" g "|" v "\n" L $0 R }' $d.q.fa >> q.fa
	done < $d.pos
done
echo "queries $(awk '/^>/' q.fa | wc -l)"
for a in dep1=$T1 dep2=$T2 a25h1=$G/asm25/tri.hic.hap1.p_ctg.fa a25h2=$G/asm25/tri.hic.hap2.p_ctg.fa hicanu=$G/asm2/hicanu/tri.contigs.fasta; do
	n=${a%%=*}; f=${a#*=}
	minimap2 -cx asm20 -N 5 -t 16 "$f" q.fa 2>/dev/null | awk -F'\t' -v OFS='\t' -v n=$n '{ for(i=13;i<=NF;i++) if($i~/^NM:i:/) nm=substr($i,6)+0; nm += $2-($4-$3); print $1, n, nm }' > whole_$n.tsv
	echo "$n done $(date +%T)"
done
cat whole_*.tsv | awk -F'\t' -v OFS='\t' '{ k=$1; if(!(k in B) || $3<B[k]){B[k]=$3; A[k]=$2} else if($3==B[k]) A[k]=A[k] "," $2 } END{ for(k in B) print k, B[k], A[k] }' | sort > whole_best.tsv
echo "query best_NM assemblies_at_that_NM"; cat whole_best.tsv
echo WHOLE_DONE
