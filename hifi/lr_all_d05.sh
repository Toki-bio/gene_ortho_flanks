#!/bin/bash
# Plan step 6 (2026-12-02): the final recovery run of 2026-11-05 (lr_all.sh, sineclose 0.6.0) repeated with sineclose master d05a7e0 and
# --read-consensus (READ fills = majority vote after the parent split). Same genomes, gaps, reads, six fill sources, meryl db, calibration
# windows. New folder; the old lr_all/ is only read. Then gap by gap against the old run: status, action, own candidate, fill sequence.
# usage: setsid nohup bash lr_all_d05.sh > lr_all_d05.log 2>&1 &
set -uo pipefail
G=/home/toki/gof; W=$G/lr_all_d05; OLD=$G/lr_all; S=$W/code
T1=/home/toki/Sicista2026/reference/GCA_982266845.1_mSicTri.1_genomic.fna
T2=/home/toki/Sicista2026/demog/genomes/tri_hap2.fna
export LC_ALL=C TMPDIR=$W/tmp
export PATH=/home/toki/miniforge3/envs/rapidgz/bin:/home/toki/miniforge3/envs/sinederella/bin:/home/toki/miniforge3/envs/asm25/bin:/home/toki/miniforge3/envs/lrtools/bin:/home/toki/miniforge3/envs/jf/bin:$PATH
cd "$W" || exit 1
mkdir -p "$TMPDIR" code
trap 'echo "ERR line $LINENO $(date +%T)"' ERR
tar -xf master.tar -C code
gcc -O3 -march=native -fopenmp -o code/fast/scfish2 code/fast/scfish2.c || { echo "scfish2 build failed"; exit 1; }
echo "## unit tests"; bash code/lr_bash/test_phase.sh; bash code/lr_bash/test_cons.sh | awk '/FAIL/{f++} END{print "test_cons fails", f+0}'
cp $OLD/dep1.gaps.tsv $OLD/dep2.gaps.tsv .
ALTS="a25h1=$G/asm25/tri.hic.hap1.p_ctg.fa a25h2=$G/asm25/tri.hic.hap2.p_ctg.fa wgsp=$G/wgs/tri.bp.p_ctg.fa wgsa=$G/wgs/tri.bp.a_ctg.fa hicanu=$G/asm2/hicanu/tri.contigs.fasta"
run() { # name genome other
	bash $S/lr_bash/sineclose_lr.sh "$2" "$1.gaps.tsv" --reads hifi=$G/reads/ERR16751478.fastq.gz --alt other="$3" $ALTS \
		--scfish2 $S/fast/scfish2 -t 24 --genesearch --meryl $G/sqc/hifi.meryl --calib-windows 2000 --read-consensus -o "$1" > "$1.log" 2>&1
	echo "$1 exit $?"
}
date
run dep1 $T1 $T2 &
run dep2 $T2 $T1 &
wait
date
for d in dep1 dep2; do
	tail -2 $d.log | cut -c1-250
	echo "== $d: old (0.6.0) -> new (d05a7e0) status / action"
	awk -F'\t' 'FNR==1{next} FILENAME==ARGV[1]{o[$1]=$5" "$6; next} {n[o[$1]" -> "$5" "$6]++} END{for(k in n) print n[k], k}' $OLD/$d/gaps_class.tsv $d/gaps_class.tsv | sort -k1,1nr
	echo "== $d: gaps acted on (insert/join/genesearch) in both runs: same own candidate type, same fill sequence?"
	awk -F'\t' -v OFS='\t' 'FNR==1{next} FILENAME==ARGV[1]{os[$1]=$6; oo[$1]=$8; next} FILENAME==ARGV[2]{ns[$1]=$6; no[$1]=$8; next}
		FILENAME==ARGV[3]{ k=$1 SUBSEP $2; OF[k]=$4; next }
		{ k=$1 SUBSEP $2; NF_[k]=$4 }
		END{ for(g in os){ a=os[g]; b=ns[g]; if(!(a~/insert|join|genesearch/ && b~/insert|join|genesearch/)) continue
		       of=OF[g SUBSEP oo[g]]; nf=NF_[g SUBSEP no[g]]; src=(substr(no[g],1,5)=="READ_")?"READ":(no[g]=="DIRECT"?"DIRECT":"ALT")
		       r=(of==nf)?"same":(length(of)==length(nf)?"diff_same_len":"diff_len"); c[src" "r]++ }
		     for(k in c) print c[k], k }' $OLD/$d/gaps_class.tsv $d/gaps_class.tsv $OLD/$d/cands.tsv $d/cands.tsv | sort -k2
done
echo LR_ALL_D05_DONE
