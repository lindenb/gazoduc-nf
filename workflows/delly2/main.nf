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
//include {ANNOTATE_SV_VCF_01} from "../../subworkflows/annotation/annotation.sv.01.nf"
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { META_TO_PED                              } from '../../subworkflows/pedigree/meta2ped'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions'
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams2'
include { DELLY                                    } from '../../subworkflows/delly2'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { JVARKIT_SVLEN                            } from '../../modules/jvarkit/svlen'
include { CALL_DELLY as CALL_DELLY_CNV             } from '../../modules/delly2/call'
include { CALL_DELLY as GENOTYPE_DELLY_CNV         } from '../../modules/delly2/call'
include { MERGE_GENOTYPES as MERGE_GENOTYPES_CNV   } from '../../modules/delly2/mergegt'
include { MERGE_DELLY as MERGE_DELLY_CNV           } from '../../modules/delly2/merge'
include { FILTER_DELLY as FILTER_DELLY_CNV         } from '../../modules/delly2/filter'
include { DELLY_GENOTYPE as DELLY_GENOTYPE_VCF     } from '../../subworkflows/delly2/genotype'

workflow {
	  	if(params.fasta==null) {
			exit(-1,"undefined --fasta");
			}
		if(params.samplesheet==null) {
			exit(-1,"undefined --samplesheet");
			}


        versions = channel.empty()
        multiqc  = channel.empty()

		 def metadata= [
      		id: "delly2"
      		]
  		PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_scatter:true,
				with_complement:true,
				with_bed:true
				),
			channel.fromPath(params.fasta).map{f->[[id:f.baseName],f]}
			)
  		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)
  		
		
		READ_SAMPLESHEET(
			[arg_name:"samplesheet"],
			params.samplesheet
			)
		versions = versions.mix(READ_SAMPLESHEET.out.versions)
  		
  		META_TO_BAMS(
  			metadata ,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
  			READ_SAMPLESHEET.out.samplesheet
  			)
  		versions = versions.mix(META_TO_BAMS.out.versions)
  		
  		bams_ch = META_TO_BAMS.out.bams
  		
  		META_TO_PED(
			metadata, 
			channel.empty(),
			bams_ch.map{t->t[0]}
			)
    	versions = versions.mix(META_TO_PED.out.versions)
    	
		exclude_bed = PREPARE_ONE_REFERENCE.out.complement_bed

		if(	parseBoolean(params.cnv_mode)) {

			/* check only one reference for CNVs */
			bams_ch.map{_meta,_bam,_bai,fasta,_fai,_dict->fasta}
				.mix(PREPARE_ONE_REFERENCE.out.fasta.map{_meta,fasta->fasta})
				.map{f->[f.toRealPath(),f]}
				.groupTuple()
				.count()
				.filter{n->n!=1}
				.subscribe{n->exit(-1,"CNV call designed for one reference but got ${n}")}

			DOWNLOAD_CNV_EXCLUDE(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict			
				)
			versions = versions.mix(DOWNLOAD_CNV_EXCLUDE.out.versions)
			exclude_ch = DOWNLOAD_CNV_EXCLUDE.out.tsv
			}
		else
			{
			DOWNLOAD_EXCLUDE(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				exclude_bed,
				)
			versions = versions.mix(DOWNLOAD_EXCLUDE.out.versions)
			exclude_ch = DOWNLOAD_EXCLUDE.out.bed
			}

		/*********************************************************
		 *
		 * CNV MODE
		 *
		 */
		if(	parseBoolean(params.cnv_mode)) {
			dispatch = bams_ch
				.multiMap{meta,bam,bai,fasta,fai,_dict->
					fasta: [[id:meta.fasta_id],fasta]
					fai : [[id:meta.fasta_id],fai]
					bam: [meta,bam,bai]
					}
			
			if(isBlank(params.genotype_vcf)) {
				CALL_DELLY_CNV(
					dispatch.fasta,
					dispatch.fai,
					exclude_ch,
					[[id:"nogenotypevcf"],[],[]],
					dispatch.bam
					)
				versions = versions.mix(CALL_DELLY_CNV.out.versions)


				MERGE_DELLY_CNV(
					PREPARE_ONE_REFERENCE.out.fasta,
					PREPARE_ONE_REFERENCE.out.fai,
					CALL_DELLY_CNV.out.vcf
						.flatMap{_meta,vcf,tbi->[vcf,tbi]}
						.collect()
						.map{t->[[id:"dellycnv"],t.sort()]}
					)
				versions = versions.mix(MERGE_DELLY_CNV.out.versions)
				genotype_vcf = MERGE_DELLY_CNV.out.vcf
				}
			else
				{
				genotype_vcf = channel.of([
						[id:"delly.cnv"],
						file("${params.genotype_vcf}"),
						file("${params.genotype_vcf}${params.genotype_vcf.endsWith("bcf")?".csi":".tbi"}")
						])
				}

			GENOTYPE_DELLY_CNV(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				exclude_ch,
				genotype_vcf,
				dispatch.bam
				)
			versions = versions.mix(GENOTYPE_DELLY_CNV.out.versions)

			MERGE_GENOTYPES_CNV(
				GENOTYPE_DELLY_CNV.out.vcf
					.flatMap{_meta,vcf,tbi->[vcf,tbi]}
					.collect()
					.map{t->[[id:"delly.cnv"],t.sort()]}
				)
			versions = versions.mix(MERGE_GENOTYPES_CNV.out.versions)

			FILTER_DELLY_CNV(
					PREPARE_ONE_REFERENCE.out.fasta,
					PREPARE_ONE_REFERENCE.out.fai,
					MERGE_GENOTYPES_CNV.out.vcf
					)
			versions = versions.mix(FILTER_DELLY_CNV.out.versions)

			vcf4annotsv_ch = FILTER_DELLY_CNV.out.vcf.map{meta,vcf,_idx->[meta,vcf]}
			}
		/*********************************************************
		 *
		 * NON-CNV MODE
		 *
		 */
		else
		  	{
			if(isBlank(params.genotype_vcf)) {
				DELLY(
					metadata,
					PREPARE_ONE_REFERENCE.out.fasta,
					PREPARE_ONE_REFERENCE.out.fai,
					PREPARE_ONE_REFERENCE.out.dict,
					exclude_ch,
					bams_ch
					)
				versions = versions.mix(DELLY.out.versions)
				vcf4annotsv_ch = DELLY.out.vcf.map{meta,vcf,_idx->[meta,vcf]}
				}
			else {
				genotype_vcf = channel.of([
						[id:"genotype"],
						file("${params.genotype_vcf}"),
						file("${params.genotype_vcf}${params.genotype_vcf.endsWith("bcf")?".csi":".tbi"}")
						])

				DELLY_GENOTYPE_VCF(
					metadata.plus([
						with_merge:true
						]),
					PREPARE_ONE_REFERENCE.out.fasta,
					PREPARE_ONE_REFERENCE.out.fai,
					PREPARE_ONE_REFERENCE.out.dict,
					genotype_vcf,
					exclude_ch,
					bams_ch
					)
				vcf4annotsv_ch = DELLY_GENOTYPE_VCF.out.vcf.map{meta,vcf,_idx->[meta,vcf]}
				}
			}

		JVARKIT_SVLEN(vcf4annotsv_ch)
		versions = versions.mix(JVARKIT_SVLEN.out.versions)
		vcf4annotsv_ch = JVARKIT_SVLEN.out.vcf




	COMPILE_VERSIONS(versions.collect().map{t->t.sort()})

	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[metadata,files.sort()]}
		)
	
	runOnComplete(workflow)
	}



process README {
executor "local"
input:
	val(meta)
	tuple val(meta2),path(select_code)
output:
	tuple val(meta),path("README.md"),emit:readme
script:
"""

if ${select_code?true:false}
then
cat << '__EOF__' >> README.md
## Variant Filtration

VCF was filtered with jvarkit:vcffilterjdk :
```
__EOF__

cat "${select_code}" >> README.md

cat << '__EOF__' >> README.md
```
__EOF__

fi

cat << '__EOF__' >> README.md

## Output

Le fichier *.filterjdk.vcf.gz contient les variants selectionnes.

Le fichier *.annotSV.tsv est annote avec AnnotSV ( https://lbgi.fr/AnnotSV/ ).

Pour chaque variant DUP/DEL/CNV dans le fichier *.filterjdk.vcf.gz je fais un plot de couverture (dossier 'PDFS').
Les autres variants (INV, BND) ne sont pas affiches
Plus le SV est petit moins la variation de couverture va etre precise. Donc, il se mefier des petits SV et aller voir directement dans IFV.

Les variants sont affiches sous forme de table en texte ( "*.table.txt" ) ou en html ( "*.table.html") a ouvrir dans un navigateur web

Le dossier pipeline info contient les metadonnees du pipeline d'analyse

```
.
|-- ${params.prefix}merge.annotsv.annotSV.tsv
|-- ${params.prefix}merge.annotsv.annotSV.unannotated.tsv
|-- ${params.prefix}merge.filterjdk.vcf.gz
|-- ${params.prefix}merge.sv.bcf
|-- ${params.prefix}merge.sv.bcf.csi
|-- ${params.prefix}merge.sv.bcf.md5
|-- ${params.prefix}merge.table.html
|-- ${params.prefix}merge.table.txt
|-- PDFS
|   |-- chr1_110574180_110574213.pdf
|   |-- chr1_116681215_116685041.pdf
|   |-- chr1_117327551_117329315.pdf
|   |-- chr1_125075396_125085637.pdf
|   |-- chr1_25958459_25958517.pdf
|   |-- chr2_26749171_26752412.pdf
|   |-- chr3_20715450_20715481.pdf
|   |-- chr4_32809089_32809117.pdf
|   |-- chr5_36057070_36057553.pdf
|   |-- chr6_23055342_23055401.pdf
|   |-- chr6_131451726_131452541.pdf
|   |-- chr7_109213393_109213421.pdf
|   `-- index.html
`-- pipeline_info
    |-- execution_report_2025-12-01_11-58-08.html
    |-- execution_timeline_2025-12-01_11-58-08.html
    |-- execution_trace_2025-12-01_11-58-08.txt
    `-- pipeline_dag_2025-12-01_11-58-08.html

```
__EOF__
"""
}



process DOWNLOAD_EXCLUDE {
tag "${meta.id}"
label "process_single"
afterScript "rm -f jeter.bed jeter2.bed jeter.interval_list"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta ),path(complement_bed)
output:
	tuple val(meta ),path("*.bed"),optional:true,emit:bed
	path("versions.yml"),emit:versions
script:
	def url_hg19="https://raw.githubusercontent.com/hall-lab/speedseq/master/annotations/ceph18.b37.lumpy.exclude.2014-01-15.bed"
	def url_hg38="http://cf.10xgenomics.com/supp/genome/GRCh38/sv_blacklist.bed"
	def url0 =(
		meta1.ucsc_name.equals("hg19")
		?url_hg19
		:meta1.ucsc_name.equals("hg38")
			?url_hg38
			:""
		)
	def regex= task.ext.regex?:"^(chr)?[0-9XY]+\$"
	def url= task.ext.url?:url0
	def prefix = task.ext.prefix?:"exclude"
"""
hostname 1>&2
mkdir -p TMP

cp ${complement_bed} TMP/exclude.bed 


awk -F '\t' '!(\$1 ~ /${regex}/) {printf("%s\t0\t%s\\n",\$1,\$2);}' "${fai}" >> TMP/exclude.bed

if ${!url.isEmpty()}
then

	curl -L "${url}" |\\
		cut -f 1,2,3|\\
		jvarkit bedrenamechr -R "${fasta}" --column 1 --convert SKIP >> TMP/exclude.bed 

fi

sort -T TMP -t '\t' -k1,1 -k2,2n TMP/exclude.bed |\
	bedtools merge > "${prefix}.bed"

touch versions.yml
"""
stub:
	def prefix = task.ext.prefix?:"exclude"
"""
touch versions.yml ${prefix}.bed
"""
}

process DOWNLOAD_CNV_EXCLUDE {
tag "${meta.id}"
label "process_single"
afterScript "rm -f jeter.bed jeter2.bed jeter.interval_list"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta ),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
output:
	tuple val(meta ),path("*.map.excl.tsv.gz"),optional:true,emit:tsv
	path("versions.yml"),emit:versions
script:
	def url_hg19="https://gear-genomics.embl.de/data/delly/human.GRCh37.map.excl.tsv.gz"
	def url_hg38="https://gear-genomics.embl.de/data/delly/human.GRCh38.map.excl.tsv.gz"
	def url0 =(
		meta.ucsc_name.equals("hg19")
		?url_hg19
		:meta.ucsc_name.equals("hg38")
			?url_hg38
			:""
		)
	def regex= task.ext.regex?:"^(chr)?[0-9XY]+\$"
	def url= task.ext.url?:url0
	def prefix = task.ext.prefix?:"exclude"
"""
hostname 1>&2
mkdir -p TMP


if ${!url.isEmpty()}
then

	curl -L "${url}" |\\
		jvarkit bedrenamechr -R "${fasta}" --column 1 --convert SKIP >> TMP/exclude.bed 

fi

awk -F '\t' '!(\$1 ~ /${regex}/) {printf("%s\\n",\$1);}' "${fai}" >> TMP/exclude.bed

gzip TMP/exclude.bed

mv TMP/exclude.bed.gz "${prefix}.map.excl.tsv.gz"

touch versions.yml
"""
stub:
	def prefix = task.ext.prefix?:"exclude"
"""
touch versions.yml ${prefix}.bed
"""
}
