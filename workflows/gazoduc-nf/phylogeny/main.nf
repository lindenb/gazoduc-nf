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
include { BCFTOOLS_MERGE                           } from '../../../modules/bcftools/merge3'
include { BCFTOOLS_CONCAT                          } from '../../../modules/bcftools/concat3'
include { BCFTOOLS_GENOTYPE                        } from '../../../modules/bcftools/genotype'
include { META_TO_BAMS                             } from '../../../subworkflows/samtools/meta2bams2'
include { READ_SAMPLESHEET                         } from '../../../subworkflows/nf/read_samplesheet'
include { GATK_GENOTYPE_VCF                        } from '../../../modules/gatk/genotypevcf'
include { makeKey                                  } from '../../../modules/utils/functions.nf'
include { runOnComplete                            } from '../../../modules/utils/functions.nf'
include { SPLIT_N_VARIANTS                         } from '../../../modules/jvarkit/splitnvariants'
include { jvarkitJar                               } from '../../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../../subworkflows/samtools/prepare.one.ref2'
include { BCFTOOLS_STATS                           } from '../../../modules/bcftools/stats'
include { MULTIQC                                  } from '../../../modules/multiqc'
include { JVARKIT_VCF_SET_DICTIONARY as VCFSETDICT1} from '../../../modules/jvarkit/vcfsetdict'
include { JVARKIT_VCF_SET_DICTIONARY as VCFSETDICT2} from '../../../modules/jvarkit/vcfsetdict'
include { MSA_TO_MSA                               } from '../../../modules/jvarkit/msa2msa'
include { HAPLOTYPECALLER_DIRECT                   } from '../../../modules/gatk/hapcallerdirect'
include { JVARKIT_BED_RENAME_CONTIGS               } from '../../../modules/jvarkit/bedrenamechr'
include { JVARKIT_VCFGNOMAD                        } from '../../../modules/jvarkit/vcfgnomad'
include { BCFTOOLS_INDEX                           } from '../../../modules/bcftools/index'
include { BCFTOOLS_CONSENSUS                       } from '../../../modules/bcftools/consensus'
include { CAT as CONCAT_FASTA                      } from '../../../modules/utils/cat'
include { IQTREE                                   } from '../../../modules/gazoduc-nf/iqtree/iqtree'
include { COMPILE_VERSIONS                         } from '../../../modules/versions/main.nf'
include { SAMTOOLS_FAIDX_QUERY as GET_WILD_FASTA   } from '../../../modules/samtools/faidx.query'
include { BCFTOOLS_QUERY_SAMPLES                   } from '../../../modules/bcftools/query.samples'

workflow {
		versions =channel.empty()
		multiqc = channel.empty()

		

		if(params.fasta==null) {
			exit(-1,"undefined --fasta")
			}
		//def main_fasta_id = file(params.fasta).toRealPath().toString().md5()

		if(params.samplesheet==null) {
			exit(-1,"undefined --samplesheet")
			}

		if(params.bed==null) {
			exit(-1,"undefined --bed")
			}
		
		if(params.gnomad==null) {
			exit(-1,"undefined --gnomad")
			}

		def metadata = [id:"philogeny"]

		PREPARE_ONE_REFERENCE(
			metadata.plus([with_scatter:false, with_bed:false]),
			channel.fromPath(params.fasta).map{t->[[id:t.baseName],t]}
			)
		versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	/* Read samplesheet */
		READ_SAMPLESHEET(
			metadata.plus([arg_name:"samplesheet"]),
			params.samplesheet
			)
		versions = versions.mix(READ_SAMPLESHEET.out.versions)

		/** extract BAM/bai/fasta/fai/dict from samplesheet */
		META_TO_BAMS(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			READ_SAMPLESHEET.out.samplesheet
			)
		versions = versions.mix(META_TO_BAMS.out.versions)


		//add fasta-id
		bams_ch = META_TO_BAMS.out.bams.map{meta,bam,bai,fasta,fai,dict->[
			meta.plus([fasta_id:fasta.toRealPath().toString().md5()]),
			bam,
			bai,
			fasta,
			fai,
			dict
			]}

		all_references = bams_ch.map{meta,_bam,_bai,fasta,fai,dict->[
				[id:meta.fasta_id,fasta_id: meta.fasta_id],
				fasta,
				fai,
				dict
				]}
			.groupTuple()
			.map{meta,fastas,fais,dicts->[meta,fastas.sort()[0],fais.sort()[0],dicts.sort()[0]]}
		
		all_references.count().map{c->"number of references: ${c}"}

		bed_ch = channel.fromPath(params.bed).map{t->[[id:t.baseName],t]}




		dispatch1_ch = all_references.combine(bed_ch)
			.multiMap{meta1,_fasta,_fai,dict,meta2,bed->
				dict : [meta1,dict]
				bed: [meta2.plus(fasta_id: meta1.fasta_id),bed]
				}
		JVARKIT_BED_RENAME_CONTIGS(
			dispatch1_ch.dict,
			dispatch1_ch.bed
			)
		versions = versions.mix(JVARKIT_BED_RENAME_CONTIGS.out.versions)
		//
		dispatch2_ch = bams_ch.combine(JVARKIT_BED_RENAME_CONTIGS.out.bed)
			.filter{meta1,_bam,_bai,_fasta,_fai,_dict,meta2,_bed->meta1.fasta_id == meta2.fasta_id}
			.multiMap{meta1,bam,bai,fasta,fai,dict,meta2,bed->
				fasta: [[id:meta1.fasta_id],fasta]
				fai: [[id:meta1.fasta_id],fai]
				dict: [[id:meta1.fasta_id],dict]
				bam_bed : [meta1.plus(bed_id:meta2.id),[bam,bai],bed]
				}
		

		HAPLOTYPECALLER_DIRECT(
			dispatch2_ch.fasta,
			dispatch2_ch.fai,
			dispatch2_ch.dict,
			[[id:"nodbsnp"],[],[]],
			[[id:"noped"],[]],
			dispatch2_ch.bam_bed
			)
		versions = versions.mix(HAPLOTYPECALLER_DIRECT.out.versions)

		BCFTOOLS_MERGE(
			HAPLOTYPECALLER_DIRECT.out.vcf
				.flatMap{_meta,vcf,tbi,_bed->[vcf,tbi]}
				.collect()
					.map{a->[[id:metadata.id],a.sort()]}
        	)
        versions= versions.mix(BCFTOOLS_MERGE.out.versions)

		


		CLEANUP_VCF(
			BCFTOOLS_MERGE.out.vcf.map{meta,vcf,_tbi->[meta,vcf]}
			)
		versions = versions.mix(CLEANUP_VCF.out.versions)
		

		/* remove frequent variants */
		gnomad_vcf = [[id:"gnomad"],file("${params.gnomad}"),file("${params.gnomad}.tbi")]
		JVARKIT_VCFGNOMAD(
            gnomad_vcf,
           	CLEANUP_VCF.out.vcf
            )
		versions = versions.mix(JVARKIT_VCFGNOMAD.out.versions)

		BCFTOOLS_INDEX(JVARKIT_VCFGNOMAD.out.vcf)
		versions = versions.mix(BCFTOOLS_INDEX.out.versions)


		BCFTOOLS_QUERY_SAMPLES(BCFTOOLS_INDEX.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
		versions = versions.mix(BCFTOOLS_QUERY_SAMPLES.out.versions)


		samples_ch = BCFTOOLS_QUERY_SAMPLES.out.samples.map{_meta,f->f}.splitText().map{S->S.trim()}.map{S->[id:S]}

		BCFTOOLS_STATS(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			[[id:"nobed"],[]],
			[[id:"gtf"],[]],
			[[id:"samples"],[]],
			BCFTOOLS_INDEX.out.vcf.map{meta,vcffile,tbi->[meta,[vcffile,tbi]]}
			)
		versions = versions.mix(BCFTOOLS_STATS.out.versions)
		multiqc = multiqc.mix(BCFTOOLS_STATS.out.stats)

		/*
		VCFSETDICT1(
			PREPARE_ONE_REFERENCE.out.dict,
			JVARKIT_VCFGNOMAD.out.vcf.map{meta,vcf->[meta,vcf,[]]}
		)
		VCFSETDICT1.out.vcf.view()*/

		bed_records_ch = JVARKIT_BED_RENAME_CONTIGS.out.bed.splitCsv(sep:'\t',header:false)
			.map{meta,bed_record->[meta,"${bed_record[0]}:${1+(bed_record[1] as int)}-${bed_record[2]}"]}
			.map{meta,rgn->[meta.plus([interval:rgn, interval_id: rgn.replaceAll("[:-]","_")]),rgn]}
		
		

		vcf_ch = BCFTOOLS_INDEX.out.vcf
			.combine(bed_records_ch)
			.view()
			.combine(samples_ch)
			.map{meta1,vcf,tbi,meta2,interval_str,meta3->[
				meta1.plus([interval:"${interval_str}",interval_id:meta2.interval_id,bed_id:meta2.id,id:meta3.id]),
				vcf,
				tbi
				]}

		
		BCFTOOLS_CONSENSUS(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			[[id:"nosamples"],[]],
			vcf_ch
			)
		versions = versions.mix(JVARKIT_VCFGNOMAD.out.versions)
		


		/* add wild sequence */
		dispatch4_ch = bed_records_ch.combine(all_references)
			.filter{meta1,_interval,meta2,_fasta,_fai,_dict->meta1.fasta_id==meta2.fasta_id}
			.multiMap{meta1,interval_str,meta2,fasta,fai,_dict->
				fasta: [meta2.plus([interval:interval_str,interval_id:meta1.interval_id]),fasta]
				fai: [meta2,fai]
				}
		
		GET_WILD_FASTA(
			dispatch4_ch.fasta,
			dispatch4_ch.fai,
			[[id:"noquery"],[]]
			)
		versions = versions.mix(GET_WILD_FASTA.out.versions)


		/** concat all consensus and wild fasta */
		CONCAT_FASTA(
			BCFTOOLS_CONSENSUS.out.fasta
				.map{meta,fa->[[id:meta.interval_id],fa]}
				.mix(GET_WILD_FASTA.out.fasta.map{meta,fa->[[id:meta.interval_id],fa]})
				.groupTuple()
				.map{meta,files->[meta,files.sort()]}
			)

		MSA_TO_MSA(CONCAT_FASTA.out.output)
		versions = versions.mix(MSA_TO_MSA.out.versions)
		
		/** call iqtree */
		IQTREE(MSA_TO_MSA.out.fasta)
		versions = versions.mix(IQTREE.out.versions)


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


process CLEANUP_VCF {
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
tag "${meta.id}"
input:
		tuple val(meta ),path(vcf)
output:
		tuple val(meta ),path("*.vcf.gz"),emit:vcf
		path("versions.yml"),emit:versions
script:
	def minRatioSingleton = task.ext.ad_ratio?:0.3
	def minGQ = task.ext.minGQ?:90
	def minDP = task.ext.minDP?:10
	def maxDP = task.ext.maxDP?:300
	def prefix  = task.ext.prefix?:"${meta.id}.lowqual"
"""
mkdir -p TMP
cat << EOF > TMP/jeter.code
final  VariantContextBuilder vcb = new VariantContextBuilder(variant);

if(  variant.getGenotypes().stream().anyMatch(G->G.isHet() && G.hasAD()) &&
     variant.getGenotypes().stream()
    .filter(G->G.isHet() && G.hasAD())
    .map(G->G.getAD())
    .filter(A->A.length>=2)
    .allMatch(A0->{
        // if more than 2 item in AD heterozgous, sort and keep the two highest
        final int[] A= Arrays.copyOf(A0, A0.length);
        Arrays.sort(A);
        final int a0 = A[A.length-2];
        final int a1 = A[A.length-1];
        final double n = a0 + a1;
        if(n<=0) return true;
        double r= a1/n;
        if(r < ${minRatioSingleton} || r> (1.0 - ${minRatioSingleton})) return true;
        return false;
        })) {
        return false;
        }

if(variant.getGenotypes().stream()
    .filter(G->G.hasAltAllele() && G.hasDP())
    .mapToInt(G->G.getDP())
    .allMatch(DP->DP < ${minDP})) {
       	return false;
        }

if(variant.getGenotypes().stream()
    .filter(G->G.hasAltAllele() && G.hasDP())
    .mapToInt(G->G.getDP())
    .allMatch(DP->DP > ${maxDP})) {
		return false;
        }

if(variant.getGenotypes().stream()
    .filter(G->G.hasAltAllele() && G.hasGQ())
    .mapToInt(G->G.getGQ())
    .allMatch(GQ->GQ < ${minGQ})) {
        return false;
        }
return true;
EOF

bcftools +fill-tags ${vcf} -- -t AC,AN,AF |\\
bcftools view -m 2 -M 2 --types snps -i 'AC>0 && (AN<100 || AF< ${params.gnomad_af})' |\\
java -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP -jar ${jvarkitJar()} vcffilterjdk \\
	-f TMP/jeter.code |\\
bcftools view  -O z -o TMP/${prefix}.vcf.gz

mv TMP/${prefix}.vcf.gz ./
touch versions.yml
"""
}
