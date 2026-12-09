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
include { CCNV_EXTRACT as CCNV_EXTRACT_PON                   } from '../../../modules/gazoduc-nf/ccnv/extract'
include { CCNV_REFERENCE as CCNV_REFERENCE_PON               } from '../../../modules/gazoduc-nf/ccnv/reference'
include { CCNV_REF_QC                                        } from '../../../modules/gazoduc-nf/ccnv/refqc'
include { CCNV_PREDICT                                       } from '../../../modules/gazoduc-nf/ccnv/predict'
include { BEDTOOLS_MAKEWINDOWS                               } from '../../../modules/bedtools/makewindows'
include { BEDTOOLS_NUC                                       } from '../../../modules/gazoduc-nf/bedtools/nuc'
include { PREPARE_ONE_REFERENCE                              } from '../../../subworkflows/samtools/prepare.one.ref2'
include { READ_SAMPLESHEET as SAMPLESHEET_PON                } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS as META_TO_BAMS_PON                   } from '../../../subworkflows/samtools/meta2bams1'
include { READ_SAMPLESHEET as SAMPLESHEET_PREDICT            } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS as META_TO_BAMS_PREDICT               } from '../../../subworkflows/samtools/meta2bams1'
include { runOnComplete                                      } from '../../../modules/utils/functions.nf'
include { jvarkitJar                                         } from '../../../modules/utils/functions.nf'
include { BEDGRAPH_TO_BIGWIG                                 } from '../../../modules/ucsc/bedgraph2bigwig'
include { DOWNLOAD_CYTOBAND                                  } from '../../../modules/ucsc/download.cytobands'
include { MULTIQC                                            } from '../../../modules/multiqc'
include { COMPILE_VERSIONS                                   } from '../../../modules/versions/main.nf'
include { BCFTOOLS_MERGE as  BCFTOOLS_MERGE_CALLS            } from '../../../modules/bcftools/merge3'
include { BCFTOOLS_MERGE as  BCFTOOLS_MERGE_SEGMENTS         } from '../../../modules/bcftools/merge3'


workflow {
    versions = channel.empty()
    multiqc = channel.empty()
    metadata = [id:"ccnv"]

    if(params.fasta==null) {
        exit(-1,"undefined --fasta")
        }

	PREPARE_ONE_REFERENCE(
		metadata.plus([
            with_scatter : false,
            with_bed: false
            ]),
		channel.fromPath(params.fasta).map{t->[[id:t.baseName],t]}
		)
    versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

    if(params.mappability_bigwig==null) {
        mappability_ch = channel.of([[id:"no_mappability"],[]])
        }
    else
        {
        mappability_ch = channel.fromPath(params.mappability_bigwig).map{t->[[id:t.baseName],t]}
        }


    if(params.panel_samplesheet!=null && params.reference_ccnv==null) {
        /* Read samplesheet */
        SAMPLESHEET_PON(
            metadata.plus([arg_name:"panel_samplesheet"]),
            params.panel_samplesheet
            )
        versions = versions.mix(SAMPLESHEET_PON.out.versions)

        /** extract BAM/bai/fasta/fai/dict from samplesheet */
        META_TO_BAMS_PON(
            metadata,
            PREPARE_ONE_REFERENCE.out.fasta,
            PREPARE_ONE_REFERENCE.out.fai,
            SAMPLESHEET_PON.out.samplesheet
            )
        versions = versions.mix(META_TO_BAMS_PON.out.versions)

        dispatch1 = META_TO_BAMS_PON.out.bams
            .combine(PREPARE_ONE_REFERENCE.out.fasta)
            .combine(PREPARE_ONE_REFERENCE.out.fai)
            .multiMap{meta1,bam,bai,meta2,fasta,meta3,fai->
                fasta: [meta2,fasta]
                fai  : [meta3,fai]
                bam  : [meta1,bam,bai]
                }

        CCNV_EXTRACT_PON(
            dispatch1.fasta,
            dispatch1.fai,
            dispatch1.bam
            )
        versions = versions.mix(CCNV_EXTRACT_PON.out.versions)

        BEDTOOLS_MAKEWINDOWS(PREPARE_ONE_REFERENCE.out.fai)
        versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

        BEDTOOLS_NUC(
            PREPARE_ONE_REFERENCE.out.fasta,
            PREPARE_ONE_REFERENCE.out.fai,
            BEDTOOLS_MAKEWINDOWS.out.bed
            )
        versions = versions.mix(BEDTOOLS_NUC.out.versions)


        BEDGRAPH_TO_BIGWIG(
            PREPARE_ONE_REFERENCE.out.fai,
            BEDTOOLS_NUC.out.table
            )
        versions = versions.mix(BEDGRAPH_TO_BIGWIG.out.versions)




        dispatch2 = CCNV_EXTRACT_PON.out.ccnv.map{meta,f->[
                    filepath: "${f.name}",
                    sex : (meta.sex?:null),
                    ff : (meta.ff?:null)
                    ]
                }
            .collect()
            .map{metas->metas.sort()}
            .map{array-> groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(array))}
            .collectFile(name: 'ccnv_extract.json', newLine: true)
            .combine( CCNV_EXTRACT_PON.out.ccnv
                .map{_meta,f->f}
                .collect()
                .map{array->[array.sort()]}/* wrap in array */
                )
            .combine(PREPARE_ONE_REFERENCE.out.fasta)
            .combine(PREPARE_ONE_REFERENCE.out.fai)
            .combine(BEDGRAPH_TO_BIGWIG.out.bigWig)
            .combine(mappability_ch)
            .multiMap{json, parquet_files,meta2,fasta,meta3,fai,meta4,gc_bigwig,meta5,mappability ->
                fasta:   [meta2,fasta]
                fai   :  [meta3,fai]
                ccnv  : [[id:"panel_of_normal"],json,parquet_files]
                gc_bw : [meta4,gc_bigwig,[]/* no index */]
                mappability: [meta5,mappability]
                }
    
        CCNV_REFERENCE_PON(
            dispatch2.fasta,
            dispatch2.fai,
            dispatch2.mappability,
            dispatch2.gc_bw,
            dispatch2.ccnv
            )
        versions = versions.mix(CCNV_REFERENCE_PON.out.versions)


        ccnv_ch = CCNV_REFERENCE_PON.out.ccnv
        
        }
    else if(params.reference_ccnv!=null && params.panel_samplesheet==null) {
        ccnv_ch =channel.fromPath(params.reference_ccnv).map{t->[[id:t.baseName],t]}
        }
    else
        {
        exit(-1,"both/none  --panel_samplesheet --reference_ccnv defined")
        }

     if(params.samplesheet!=null) {
            CCNV_REF_QC(ccnv_ch)
            versions = versions.mix(CCNV_REF_QC.out.versions)

            /* Read samplesheet */
            SAMPLESHEET_PREDICT(
                metadata.plus([arg_name:"samplesheet"]),
                params.samplesheet
                )
            versions = versions.mix(SAMPLESHEET_PREDICT.out.versions)

            /** extract BAM/bai/fasta/fai/dict from samplesheet */
            META_TO_BAMS_PREDICT(
                metadata,
                PREPARE_ONE_REFERENCE.out.fasta,
                PREPARE_ONE_REFERENCE.out.fai,
                SAMPLESHEET_PREDICT.out.samplesheet
                )
            versions = versions.mix(META_TO_BAMS_PON.out.versions)


        if(params.gtf==null) {
            gtf_ch = channel.of([[id:"nogtf"],[]])
            } else
            {
            gtf_ch = channel.of([[id:"gtf"],file("${params.gtf}")])
            }


        DOWNLOAD_CYTOBAND(PREPARE_ONE_REFERENCE.out.dict)
        versions = versions.mix(DOWNLOAD_CYTOBAND.out.versions)

        dispatch3_ch = META_TO_BAMS_PREDICT.out.bams
            .combine(ccnv_ch)
            .combine(DOWNLOAD_CYTOBAND.out.bed)
            .combine(PREPARE_ONE_REFERENCE.out.fasta.join(PREPARE_ONE_REFERENCE.out.fai))
            .combine(gtf_ch)
            .combine(mappability_ch)
            .multiMap{meta1,bam,bai, meta2,ccnv, meta3,cytobands, meta4,fasta,fai, meta6,gtf, meta7,mappability->
                fasta: [meta4,fasta]
                fai: [meta4,fai]
                cytobands: [meta3,cytobands]
                gtf: [meta6,gtf]
                bam : [meta1,bam,bai]
                ccnv: [meta2,ccnv]
                mappability : [meta7,mappability]
                }

        CCNV_PREDICT(
            dispatch3_ch.fasta,
            dispatch3_ch.fai,
            dispatch3_ch.cytobands,
            dispatch3_ch.gtf,
            dispatch3_ch.mappability,
            dispatch3_ch.ccnv,
            dispatch3_ch.bam
            )
        versions = versions.mix(CCNV_PREDICT.out.versions)
        multiqc = multiqc.mix(CCNV_PREDICT.out.json)

        CONVERT_BIN_BEDS(CCNV_PREDICT.out.bins_bed.map{meta,bed,_tbi->[meta,bed]})
        versions = versions.mix(CONVERT_BIN_BEDS.out.versions)
            

        MERGE_BIN_BEDS(
                CONVERT_BIN_BEDS.out.tsv
                .map{_meta,bed->bed}
                .collect()
                .map{array->[[id:metadata.id],array.sort()]}
            )
         versions = versions.mix(MERGE_BIN_BEDS.out.versions)

        MAKE_JVARKIT_INDEXCOV_CMD(
            PREPARE_ONE_REFERENCE.out.dict,
            MERGE_BIN_BEDS.out.bed.map{meta,bed,_t->[meta,bed]}
            )

        BCFTOOLS_MERGE_CALLS(
             CCNV_PREDICT.out.calls_vcf
                .flatMap{_meta,vcf,tbi->[vcf,tbi]}
                .collect()
                .map{array->[[id:"ccnv_calls"],array.sort()]}
            )
        versions = versions.mix(BCFTOOLS_MERGE_CALLS.out.versions)

        BCFTOOLS_MERGE_SEGMENTS(
             CCNV_PREDICT.out.calls_vcf
                .flatMap{_meta,vcf,tbi->[vcf,tbi]}
                .collect()
                .map{array->[[id:"ccnv_segments"],array.sort()]}
            )
        versions = versions.mix(BCFTOOLS_MERGE_SEGMENTS.out.versions)


        }


    // DOWNLOAD_CYTOBAND.out.bed
    COMPILE_VERSIONS(versions.collect().map{t->t.sort()})

	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[[id:"igvregport"],files.sort()]}
		)


    runOnComplete(workflow);
}


/**
>>> 8101
$1          #contig : chr1
$2            start : 40495000
$3              end : 40500000
$4               id : chr1:40495000-40500000
$5            ratio : -0.043572
$6           zscore : -0.497096
$7           weight : 122.005528
$8   reference_size : 747
$9           masked : false
$10          branch : autosomal
<<< 8101

*/
process CONVERT_BIN_BEDS {
executor "local"
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
    tuple val(meta),path(bins_gz)
output:
     tuple val(meta),path("*.tsv.gz"),emit:tsv
     path("versions.yml"),emit:versions
script:
    def prefix=task.ext.prefix?:"${meta.id}"
"""
echo '#chrom|start|end\t${meta.id}' > jeter.tsv
gunzip -c "${bins_gz}" |\\
    awk -F '\t' '(NR>1) {printf("%s|%s|%s\t%s\\n",\$1,\$2,\$3, (\$9=="true"?1.0:(1.0+(\$5*1.0))));}' |\\
    LC_ALL=C sort -S '${task.memory.mega}M' -T . -t '\t' -k1,1 >> jeter.tsv

gzip jeter.tsv
mv  jeter.tsv.gz "${prefix}.tsv.gz"

touch versions.yml
"""
}

process MERGE_BIN_BEDS {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP Makefile"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
input:
    tuple val(meta),path(norms)
output:
    tuple val(meta),path("*.bed.gz"),path("*.bed.gz.tbi"),emit:bed
    path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}.indexcov-like"
"""
mkdir -p TMP
set -x

cat << EOF > TMP/jeter.list
${norms.join("\n")}
EOF


cat << '__EOF__' > TMP/jeter.awk

function merge(fileA,fileB,level) {
	ID_GENERATOR++;
	filename=sprintf("TMP/tmp.%s.txt",ID_GENERATOR);
	printf("%s : %s %s\\n",filename,fileA,fileB);
	printf("\tmkdir -p \$(dir \$@) && LC_ALL=C join -t '\t' -1 1 -2 1 %s %s  | LC_ALL=C sort -S ${task.memory.giga}G -T TMP  -t '\t' -k1,1 > \$@ && rm -v %s %s\\n",fileA,fileB,fileA,fileB);
	return filename;
	}

BEGIN {
	ID_GENERATOR=0;
	printf("SHELL=/bin/bash\\n.PHONY=all\\nall: TMP/final.txt\\n\\n");
	}

	{
    f = sprintf("TMP/jeter.prim.%d.txt",NR);
    printf("%s: %s\\n",f,\$0);
    printf("\tgunzip -c \$< | LC_ALL=C sort -S ${task.memory.giga}G -T TMP  -t '\t' -k1,1 > \$@\\n");
	remain[NR]=f;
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
		printf("\tmv -v \$< \$@\\n");
		}
	}
__EOF__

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

process MAKE_JVARKIT_INDEXCOV_CMD {
input:
    tuple val(meta1),path(dict)
    tuple val(meta2),path(tabix)
output:
    tuple val(meta2),path("*.sh"),emit:sh
script:
"""
cat << '__EOF__' > swingindexcov.sh
#!/bin/bash
set -x
java -jar ${jvarkitJar()} \\
    swingindexcov \\
    -R ${dict.toRealPath()} \\
    ${tabix.toRealPath()}
__EOF__
chmod +x swingindexcov.sh 
"""

}
