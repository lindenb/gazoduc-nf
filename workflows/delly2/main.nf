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
include { assertKeyExistsAndNotEmpty               } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { META_TO_PED                              } from '../../subworkflows/pedigree/meta2ped'
include { MULTIQC                                  } from '../../subworkflows/multiqc'
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams2'
include { DELLY                                    } from '../../subworkflows/delly2'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { JVARKIT_VCFFILTERJDK                     } from '../../modules/jvarkit/vcffilterjdk'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_HTML      } from '../../modules/jvarkit/vcf2table'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_TXT       } from '../../modules/jvarkit/vcf2table'
include { ANNOTSV                                  } from '../../subworkflows/annotsv'
include { BCFTOOLS_QUERY                           } from '../../modules/bcftools/query'
include { BCFTOOLS_VIEW                            } from '../../modules/bcftools/view'
include { PLOT_COVERAGE_01                         } from '../../subworkflows/plotdepth'
include { GTF_INPUT                                } from '../../subworkflows/nf/gtf_input'
include { DOWNLOAD_GNOMAD_SV                       } from '../../modules/gnomad_sv/download.vcf'
include { JVARKIT_VCFGNOMADSV                      } from '../../modules/jvarkit/vcfgnomadsv'
include { JVARKIT_SVLEN                            } from '../../modules/jvarkit/svlen'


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

		DOWNLOAD_EXCLUDE(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			exclude_bed
			)
		versions = versions.mix(DOWNLOAD_EXCLUDE.out.versions)

    	DELLY(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			DOWNLOAD_EXCLUDE.out.bed,
			bams_ch
			)
		versions = versions.mix(DELLY.out.versions)
    	
		filter_code = [[id:"no_code"],[]]
		

		vcf4annotsv_ch = DELLY.out.vcf.map{meta,vcf,_idx->[meta,vcf]}

	        JVARKIT_SVLEN(vcf4annotsv_ch)
        	versions = versions.mix(JVARKIT_SVLEN.out.versions)
	        vcf4annotsv_ch = JVARKIT_SVLEN.out.vcf



		if(parseBoolean(params.with_gnomadsv)) {
			DOWNLOAD_GNOMAD_SV( PREPARE_ONE_REFERENCE.out.dict )
			versions = versions.mix(DOWNLOAD_GNOMAD_SV.out.versions)
			
			JVARKIT_VCFGNOMADSV(
				DOWNLOAD_GNOMAD_SV.out.vcf,
				vcf4annotsv_ch
				)
			versions = versions.mix(JVARKIT_VCFGNOMADSV.out.versions)
			vcf4annotsv_ch = JVARKIT_VCFGNOMADSV.out.vcf
			}


		if(params.jvarkit_vcffilter_script!=null) {
			filter_code = channel.of(params.jvarkit_vcffilter_script).map{f->[[id:f.baseName],f]}
			JVARKIT_VCFFILTERJDK(
				filter_code,
				META_TO_PED.out.pedigree,
				vcf4annotsv_ch
				)
			versions = versions.mix(JVARKIT_VCFFILTERJDK.out.versions)


			vcf4annotsv_ch = JVARKIT_VCFFILTERJDK.out.vcf

			VCF_TO_HTML(
				META_TO_PED.out.pedigree,
				JVARKIT_VCFFILTERJDK.out.vcf
				)
			versions = versions.mix(VCF_TO_HTML.out.versions)
			VCF_TO_TXT(
				META_TO_PED.out.pedigree,
				JVARKIT_VCFFILTERJDK.out.vcf
				)
			versions = versions.mix(VCF_TO_TXT.out.versions)


			BCFTOOLS_QUERY( JVARKIT_VCFFILTERJDK.out.vcf )
			versions = versions.mix(BCFTOOLS_QUERY.out.versions)

			GTF_INPUT(
				metadata.plus([
					arg_name: "gtf",
					require_index: true,
					download: true,
					path: params.gtf
					]),
				PREPARE_ONE_REFERENCE.out.dict
				)
			versions = versions.mix(GTF_INPUT.out.versions)

			PLOT_COVERAGE_01(
				metadata,
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				GTF_INPUT.out.gtf,
				BCFTOOLS_QUERY.out.output,
				bams_ch
				)
			versions = versions.mix(PLOT_COVERAGE_01.out.versions)
			multiqc = versions.mix(PLOT_COVERAGE_01.out.multiqc)
			}

		/**
		 *
		 * ANNOTSV
		 *
		 */
		if(parseBoolean(params.with_annotsv)) {
			/* convert bcf to vcf */
			BCFTOOLS_VIEW(
				[[id:"nobed"],[]],
				[[id:"nosamples"],[]],
				vcf4annotsv_ch.map{meta,vcf->[meta,vcf,[]]}
				)
			versions = versions.mix(BCFTOOLS_VIEW.out.versions)

			ANNOTSV(
				metadata,
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				BCFTOOLS_VIEW.out.vcf
				)
			versions = versions.mix(ANNOTSV.out.versions)
			multiqc = versions.mix(ANNOTSV.out.multiqc)
			}

		README(metadata,filter_code)

    	MULTIQC(
            metadata.plus("id":"delly2"),
            META_TO_PED.out.sample2collection,
            versions,
			[[id:"no_mqc_config"],[]],
            multiqc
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
