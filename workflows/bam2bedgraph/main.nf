/*

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
The MIT License (MIT)
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/
nextflow.enable.dsl=2
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { makeKey                                  } from '../../modules/utils/functions.nf'
include { findBamIndex                             } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { BEDTOOLS_MAKEWINDOWS as BEDTOOLS_MAKEWINDOWS1 } from '../../modules/bedtools/makewindows'
include { BEDTOOLS_MAKEWINDOWS as BEDTOOLS_MAKEWINDOWS2 } from '../../modules/bedtools/makewindows'
include { BEDTOOLS_INTERSECT                       } from '../../modules/bedtools/intersect'
include { BAMS_TO_BEDGRAPH                         } from '../../modules/jvarkit/bams2bedgraph'
include { SAMTOOLS_SAMPLES                         } from '../../modules/samtools/samples'
include { BED_CLUSTER                              } from '../../modules/jvarkit/bedcluster'
include { DOWNLOAD_CHROM_INFO                      } from '../../modules/ucsc/download.chrominfo'
include { BEDGRAPH_TO_BIGWIG                       } from '../../modules/ucsc/bedgraph2bigwig'
include { MOSDEPTH as MOSDEPTH1                    } from '../../modules/mosdepth'
include { MOSDEPTH as MOSDEPTH2                    } from '../../modules/mosdepth'

workflow {

	def metadata = [id:"bam2bedgraph"]
	versions = channel.empty()
	_multiqc  = channel.empty()


	if(params.fasta==null) {
			exit(-1,"undefined --fasta");
			}
	if(params.bams==null) {
			exit(-1,"undefined --bams");
			}

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_bed : true,
				with_scatter : true,
				with_complement : false
				),
			channel.of(params.fasta)
				.map{t->file(t,checkIfExists:true)}
				.map{t->[[id:t.baseName],t]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	if(params.bed==null) {
		bed_ch = PREPARE_ONE_REFERENCE.out.fai2bed // yes, better using fai2bed than scatter: less call to the bam index
		}
	else
		{
		bed_ch = channel.of([[id:"user_bed"],file("${params.bed}",checkIfExists:true)])

		BEDTOOLS_INTERSECT(
			PREPARE_ONE_REFERENCE.out.fai,
			bed_ch.out.bed.combine( PREPARE_ONE_REFERENCE.out.scatter_bed)
				.map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]}
			)
		versions = versions.mix(BEDTOOLS_INTERSECT.out.versions)
		bed_ch = BEDTOOLS_INTERSECT.out.bed
		}

	
	

    
	bams_ch = channel.of([[id:"bams"],file("${params.bams}",checkIfExists:true)])
	SAMTOOLS_SAMPLES(
		PREPARE_ONE_REFERENCE.out.fasta,
		bams_ch
		)
    versions = versions.mix(SAMTOOLS_SAMPLES.out.versions)

	bams_ch = SAMTOOLS_SAMPLES.out.samplesheet
		.map{_meta,f->f}
		.splitCsv(sep:'\t',header:false)
		.map{row->[[id:row[0]],"${row[1]}"]}
		.map{meta,bam->[meta,file("${bam}"),findBamIndex("${bam}")]}


	if( ("${params.fraction_of_depth}" as int) <= 0 ) {
		/** extract autosome bed for mosdepth */
		AUTOSOMES_BED(bed_ch)

		dispatch_ch = bams_ch
			.combine(AUTOSOMES_BED.out.bed)
			.multiMap{meta1,bam,bai,meta2,bed->
				bed: [meta2,bed]
				bam: [meta1,bam,bai]
				}

		
		/** extract coverage with mosdepth */
		MOSDEPTH1(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			dispatch_ch.bed,
			dispatch_ch.bam
			)
		versions = versions.mix(MOSDEPTH1.out.versions)
		
		mk_samplesheet = 		MOSDEPTH1.out.summary_txt
				.splitCsv(header:true,sep:'\t')
				.filter{_meta,row->row.chrom=="total_region" && (row.mean as double) > 0}
				.join(bams_ch)
				.map{meta,row,bam,_bai->[meta.plus("avg_depth":(row.mean as double)),bam]}
				.map{meta,bam->"${bam},${meta.avg_depth}"}
				.collect()
				.map{f->[[id:"coverage"],f.sort()]}



		}
	else
		{
		mk_samplesheet = bams_ch.map{_meta,bam,_bai->"${bam},1.0"}
			.collect()
			.map{f->[[id:"coverage"],f.sort()]}
		}

	MAKE_SAMPLESHEET(mk_samplesheet)
		


	BEDTOOLS_MAKEWINDOWS1(bed_ch)
	versions = versions.mix(BEDTOOLS_MAKEWINDOWS1.out.versions)

	/* if it's an exome , group the small genome together in BED */
    BED_CLUSTER(
            PREPARE_ONE_REFERENCE.out.dict,
            BEDTOOLS_MAKEWINDOWS1.out.bed
            )
    versions = versions.mix(BED_CLUSTER.out.versions)


    dispatch_ch = BED_CLUSTER.out.bed
            .map{_meta,bed->bed}
            .map{t->(t instanceof List)?t:[t]}
            .flatMap()
            .map{bed->[[id:makeKey([bed])],bed]}
			.combine(MAKE_SAMPLESHEET.out.samplesheet)
			.multiMap{meta1,bed,_meta2,samplesheet->
				bed:[meta1,bed]
				bams:[meta1,samplesheet]
			}

	BAMS_TO_BEDGRAPH(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		dispatch_ch.bed,
		dispatch_ch.bams
		)
    versions = versions.mix(BAMS_TO_BEDGRAPH.out.versions)

	CAT_BEDS(
		BAMS_TO_BEDGRAPH.out.bed
			.map{_meta,f->f}
			.collect()
			.map{t->[[id:metadata.id],t.sort()]}
		)


	DOWNLOAD_CHROM_INFO(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_CHROM_INFO.out.versions)


	BEDGRAPH_TO_BIGWIG(
			DOWNLOAD_CHROM_INFO.out.chromInfo,
			CAT_BEDS.out.bed
			)
	versions = versions.mix(BEDGRAPH_TO_BIGWIG.out.versions)



	if(parseBoolean(params.with_indexcov_like)) {
		BEDTOOLS_MAKEWINDOWS2(PREPARE_ONE_REFERENCE.out.scatter_bed)
		versions = versions.mix(BEDTOOLS_MAKEWINDOWS2.out.versions)

		dispatch_ch = bams_ch
			.combine(BEDTOOLS_MAKEWINDOWS2.out.bed)
			.multiMap{meta1,bam,bai,meta2,bed->
				bed: [meta2,bed]
				bam: [meta1,bam,bai]
				}

		
		/** extract coverage with mosdepth */
		MOSDEPTH2(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			dispatch_ch.bed,
			dispatch_ch.bam
			)
		versions = versions.mix(MOSDEPTH2.out.versions)

		NORMALIZE_MOSDEPTH_PER_SAMPLE(
			MOSDEPTH2.out.regions_bed.join( MOSDEPTH2.out.summary_txt)
				.map{meta,bed,_tbi,summary->[meta,bed,summary]}
			)
		versions = versions.mix(NORMALIZE_MOSDEPTH_PER_SAMPLE.out.versions)
	
		MERGE_NORMALIZED_MOSDEPTH(
			NORMALIZE_MOSDEPTH_PER_SAMPLE.out.norm
				.map{_meta,f->f}
				.collect()
				.map{files->[metadata,files.sort()]}
			)
		versions = versions.mix(MERGE_NORMALIZED_MOSDEPTH.out.versions)
		}


	runOnComplete(workflow)
	}

/** autosomes for mosdepth */ 
process AUTOSOMES_BED {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),path(bed)
output:
	tuple val(meta),path("*.bed"),emit:bed
script:
	def prefix=task.ext.prefix?:"${meta.id}"
	def regex = task.ext.regex?:"^(chr)?[0-9]+\$"
"""
awk -F '\t' '\$1 ~ /${regex}/' '${bed}' > ${prefix}.autosomes.bed
test -s ${prefix}.autosomes.bed
"""
}

process MAKE_SAMPLESHEET {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),val(L)
output:
	tuple val(meta),path("*.csv"),emit:samplesheet
script:
	def prefix=task.ext.prefix?:"${meta.id}.samplesheet"
"""
echo 'bam,depth' > ${prefix}.csv
cat << EOF >>  ${prefix}.csv
${L.join("\n")}
EOF
"""
}



/** autosomes for mosdepth */ 
process CAT_BEDS {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta),path(beds)
output:
	tuple val(meta),path("*.bed.gz"),emit:bed
script:
	def prefix=task.ext.prefix?:"${meta.id}.concat"
"""
mkdir -p TMP
set +o pipefail

cat << EOF | sort > TMP/jeter.list
${beds.join(" ")}
EOF

# use first bed record to order files
cat TMP/jeter.list | while read F 
do
	gunzip -c "\${F}" | head -n 1 | cut -f1,2,3 | tr "\\n" "\t" >> TMP/tmp.bed
	echo "\${F}" >> TMP/tmp.bed
done

head  TMP/tmp.bed 1>&2

sort -T TMP -t '\t' -k1,1V -k2,2n  TMP/tmp.bed | cut -f4 > TMP/jeter.list

xargs -a TMP/jeter.list gunzip -c |bgzip  >  TMP/jeter.bed.gz

mv -v TMP/jeter.bed.gz ${prefix}.bed.gz
"""
}


/**
 * step to generate an indexcov-like structure, normalize interval by depth
 */

process NORMALIZE_MOSDEPTH_PER_SAMPLE {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
        tuple val(meta),path(regions_bed_gz),path(summary)
output:
        tuple val(meta),path("*.txt.gz"),emit:norm
	path("versions.yml"),emit:versions
script:
        def prefix=task.ext.prefix?:"${meta.id}.norm"
"""
mkdir -p TMP

# mean depth along all autosomes
# don't normalize per depth of chromosome if one big chromosome is lost
M=\$(awk -F '\t' '(\$1 ~ /^(chr)?[0-9]+_region\$/) {N1+=int(\$2)*1.0;N2+=int(\$3)*1.0;} END {printf("%f\\n",N2/N1);}' "${summary}")

echo "M=\${M}" 1>&2

gunzip -c "${regions_bed_gz}" |\\
	awk -F '\t' -vM=\${M} 'BEGIN {printf("#chrom|start|end\t${meta.id}\\n");} {F=(M*1.0);printf("%s|%s|%s\t%.2f\\n",\$1,\$2,\$3,(F<=0? 0.0 :(\$4*1.0)/F));}' |\\
	LC_ALL=C sort -T TMP -S "${task.memory.mega}M" -t '\t' -k1,1 |\\
	gzip > TMP/jeter.c.gz

mv TMP/jeter.c.gz ${prefix}.txt.gz
touch versions.yml
"""
}

process MERGE_NORMALIZED_MOSDEPTH {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
        tuple val(meta),path(norms)
output:
    tuple val(meta),path("*.bed.gz"),path("*.bed.gz.tbi"),emit:bed
    path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}.indexcov-like"
"""
mkdir -p TMP


cat << '__EOF__' > TMP/jeter2.awk
BEGIN {
	FS="\t";
	}
(NR==1) {
	for(i=1;i<=NF;i++) {
		if(\$i=="#chrom|start|end" && i>1)
			{
			x=i;
			}
		else {
			printf("%s%s",(i==1?"":"\t"),\$i);
			}
		}
	printf("\\n");
	next;
	}
	{
	for(i=1;i<=NF;i++) {
		if(i==x) continue;
		printf("%s%s",(i==1?"":"\t"),\$i);
		}
	printf("\\n");
	}
__EOF__

cat << '__EOF__' > TMP/jeter.awk
function uncompress(file) {
	if(file ~ /\\.gz\$/) {
		return sprintf("<(gunzip -c %s)",file);
		}
	els	
		{
		return file;
		}
	}

function merge(fileA,fileB,level) {
	ID_GENERATOR++;
	filename=sprintf("TMP/tmp.%s.txt",ID_GENERATOR);
	printf("%s : %s %s\\n",filename,fileA,fileB);
	printf("\tmkdir -p \$(dir \$@)\\n");
	printf("\tpaste %s %s | awk -f TMP/jeter2.awk > \$@\\n",uncompress(fileA),uncompress(fileB));
	if(level>1) printf("\trm -v %s %s\\n", fileA, fileB);
	return filename;
	}

BEGIN {
	ID_GENERATOR=0;
	printf("SHELL=/bin/bash\\n.PHONY=all\\nall: TMP/final.txt\\n\\n");
	}

	{
	remain[NR]=\$0;
	}
	
END	{
	level=1;
	n_items = NR;
	while(n_items>1) {
		printf("#\\n# level=%d (N=%d)\\n#\\n",level,n_items);
		i=1;
		delete new_array ;
		new_size=0;
		while(i<= n_items) {
			if(i+1 <= n_items) {
				f = merge(remain[i],remain[i+1], level);
				i+=2;
				}
			else
				{
				f= remain[i];
				i++;
				}
			new_size++;
			new_array[new_size] = f;
			}
		delete remain ;
		for(i = 1; i <= new_size; i++) {
			remain[i] = new_array[i];
		  	}
		n_items = new_size;
		level++;
		}
	if(n_items>0) {
		printf("#\\n# FINAL\\n#\\nTMP/final.txt : %s\\n",filename);
		printf("\tmkdir -p \$(dir \$@)\\n");
		printf("\t%s -v \$< \$@\\n",(level>1?"mv":"cp"),filename);
		}
	}
__EOF__


cat << EOF > TMP/jeter.list
${norms.join("\n")}
EOF

cat TMP/jeter.list | gawk -f TMP/jeter.awk > Makefile 

make -j ${task.cpus} 

ls -lah TMP/final.txt

tr "|" "\t" <  TMP/final.txt  |\\
	LC_ALL=C sort -S ${task.memory.giga}G -T TMP  -t '\t' -k1,1 -k2,2n > TMP/jeter2.bed
mv TMP/jeter2.bed TMP/jeter.bed
head  -n 2 TMP/jeter.bed   1>&2

# check there is only one number of cols
test \$(awk -F '\t' '{print NF}' TMP/jeter.bed | uniq | sort | uniq | wc -l) -eq 1

mv -v TMP/jeter.bed "TMP/${prefix}.bed"

bgzip "TMP/${prefix}.bed"

tabix -f -p bed "TMP/${prefix}.bed.gz"

mv -v TMP/${prefix}.bed.gz ./
mv -v TMP/${prefix}.bed.gz.tbi ./


cat << END_VERSIONS > versions.yml
"${task.process}":
        tabix: \$(tabix  --version |  awk '(NR==1){print \$NF}')
END_VERSIONS
"""
}

