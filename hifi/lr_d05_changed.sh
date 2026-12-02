#!/bin/bash
# READ fills that changed between the 6 Nov run (lr_all, 0.6.0, one read) and lr_all_d05 (vote after the parent split): each old and new
# fill compared with every ALT candidate of the same gap (the other deposited haplotype and five assemblies; minimap2 -cx asm20, best
# full-length hit): edit distance (NM) to the nearest assembly. Lower NM for the new fill = the vote moved it towards an assembly.
set -uo pipefail
G=/home/toki/gof; N=$G/lr_all_d05; OLD=$G/lr_all
export LC_ALL=C PATH=/home/toki/miniforge3/envs/sinederella/bin:$PATH
cd "$N" || exit 1
mkdir -p changed
for d in dep1 dep2; do
	awk -F'\t' -v OFS='\t' -v d=$d 'FNR==1{next} FILENAME==ARGV[1]{os[$1]=$6; oo[$1]=$8; next} FILENAME==ARGV[2]{ns[$1]=$6; no[$1]=$8; next}
		FILENAME==ARGV[3]{ OF[$1 SUBSEP $2]=$3"\t"$4; next } { NF_[$1 SUBSEP $2]=$3"\t"$4; if (substr($2,1,4)=="ALT_" && $3=="S") ALT[$1]=ALT[$1] "\n>" d "|" $1 "|" $2 "\n" $4 }
		END{ for(g in os){ a=os[g]; b=ns[g]; if(!(a~/insert|join|genesearch/ && b~/insert|join|genesearch/)) continue
		       if(substr(no[g],1,5)!="READ_") continue
		       split(OF[g SUBSEP oo[g]],x,"\t"); split(NF_[g SUBSEP no[g]],y,"\t"); if(x[2]==y[2]) continue
		       print d, g, x[1], length(x[2]), y[1], length(y[2]) > "changed/" d ".list"
		       if (x[1]=="S") print ">" d "|" g "|old\n" x[2] > "changed/" d ".q.fa"
		       if (y[1]=="S") print ">" d "|" g "|new\n" y[2] > "changed/" d ".q.fa"
		       if (g in ALT) printf "%s\n", substr(ALT[g],2) > "changed/" d ".alt.fa" } }' \
		$OLD/$d/gaps_class.tsv $d/gaps_class.tsv $OLD/$d/cands.tsv $d/cands.tsv
	[ -s changed/$d.q.fa ] && [ -s changed/$d.alt.fa ] || continue
	minimap2 -cx asm20 -N 20 changed/$d.alt.fa changed/$d.q.fa 2>/dev/null > changed/$d.paf
	# best NM per query among ALT targets of the same gap, full length (query cover >= 0.98)
	awk -F'\t' -v OFS='\t' '{ split($1,q,"|"); split($6,t,"|"); if (q[2]!=t[2] || ($4-$3)/$2 < 0.98) next
		for(i=13;i<=NF;i++) if($i~/^NM:i:/) nm=substr($i,6)+0; nm += $2 - ($4-$3); k=q[2] SUBSEP q[3]; if(!(k in B) || nm<B[k]){B[k]=nm; T[k]=t[3]} }
		END{ for(k in B){ split(k,z,SUBSEP); print z[1], z[2], B[k], T[k] } }' changed/$d.paf | sort > changed/$d.nm
done
echo "gap old_type old_len new_type new_len | best NM to an assembly: old new (assembly)"
for d in dep1 dep2; do
	awk -F'\t' -v OFS='\t' 'FILENAME==ARGV[1]{ N[$1 SUBSEP $2]=$3; A[$1 SUBSEP $2]=$4; next }
		{ o=(($2 SUBSEP "old") in N)?N[$2 SUBSEP "old"]:"NA"; n=(($2 SUBSEP "new") in N)?N[$2 SUBSEP "new"]:"NA"; print $1, $2, $3, $4, $5, $6, "|", o, n, A[$2 SUBSEP "new"] A[$2 SUBSEP "old"] }' \
		changed/$d.nm changed/$d.list 2>/dev/null
done
echo CHANGED_DONE
