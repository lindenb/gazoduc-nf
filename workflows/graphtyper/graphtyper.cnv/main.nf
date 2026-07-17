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

include {GRAPHTYPER_GENOTYPE_SV           } from '../../../modules/graphtyper/genotype_sv'
include {runOnComplete;dumpParams         } from '../../../modules/utils/functions.nf'
include {removeCommonSuffixes             } from '../../../modules/utils/functions.nf'
include {isBlank                          } from '../../../modules/utils/functions.nf'
include {MULTIQC                          } from '../../../modules/multiqc'
include {COMPILE_VERSIONS                 } from '../../../modules/versions/main.nf'
include {JVARKIT_VCF_SET_DICTIONARY       } from '../../../modules/jvarkit/vcfsetdict'
include {JVARKIT_VCF_CLUSTER              } from '../../../modules/jvarkit/vcfcluster'
include {BCFTOOLS_CONCAT                  } from '../../../modules/bcftools/concat3'
include {JVARKIT_BAM_RENAME_CONTIGS       } from '../../../modules/jvarkit/bamrenamechr'
include {PLOT_COVERAGE_01                 } from '../../../subworkflows/plotdepth'
include { PREPARE_ONE_REFERENCE           } from '../../../subworkflows/samtools/prepare.one.ref'
include {READ_SAMPLESHEET as READ_BAMS    } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS                    } from '../../../subworkflows/samtools/meta2bams1'
include { PREPARE_USER_BED                } from '../../../subworkflows/bedtools/prepare.user.bed'
include { SPLIT_N_VARIANTS                } from '../../../modules/jvarkit/splitnvariants'
include { BCFTOOLS_VIEW as AGGREGATED     } from '../../../modules/bcftools/view'

workflow {

    if(params.help) {
        dumpParams(params);
        exit 0
    }  else {
        dumpParams(params);
    }


	versions = channel.empty()
	multiqc = channel.empty()


    if(params.fasta==null) {
        exit(-1,"undefined --fasta");
        }
	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
    if(params.vcf==null) {
		exit(-1,"undefined --vcf");
		}
	multiqc = channel.empty()
	versions = channel.empty()
	def metadata = [id:"graphtyper.cnv"]
		

	PREPARE_ONE_REFERENCE(
		metadata.plus([skip_scatter:true]),
		channel.fromPath(params.fasta)
            .map{f->[[id:f.baseName],f]}
		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)
	


	//def gtf  =    [ metadata, file(params.gtf),file(params.gtf +".tbi") ]
	//def pedigree = [ metadata, []]

	READ_BAMS(
		[arg_name:"samplesheet"],
		params.samplesheet
		)
	versions = versions.mix(READ_BAMS.out.versions)
	

	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		READ_BAMS.out.samplesheet
		)
	versions = versions.mix(META_TO_BAMS.out.versions)



    

	def vcf_ch = channel.of(params.vcf)
        .map{vcf-> [
            [id:removeCommonSuffixes(file(vcf).name)],
            file(vcf),
            file("${vcf}.tbi")
            ]}



    if(isBlank(params.split_args) && isBlank(params.cluster_args)) {
        vcfs = vcf_ch
        }
    else if(!isBlank(params.split_args) && !isBlank(params.cluster_args)) {
        exit(1,-"both --split_args and --cluster_args defined")
        }
    else if(!isBlank(params.cluster_args)) {
     	JVARKIT_VCF_CLUSTER( vcf_ch.map{meta,f,_t->[meta,f]} )
	    versions = versions.mix(JVARKIT_VCF_CLUSTER.out.versions)

       vcfs = JVARKIT_VCF_CLUSTER.out.vcf
                .map{_meta,f->((f instanceof List)?f:[f])}
                .flatMap()
                .map{f->["${f.name}.tbi",f]}
        tbis = JVARKIT_VCF_CLUSTER.out.tbi
                .map{_meta,f->((f instanceof List)?f:[f])}
                .flatMap()
                .map{f->[f.name,f]}
        vcfs = vcfs.join(tbis)
            .map{_meta,f,tbi->[
                [id:removeCommonSuffixes(f.name)],
                f,
                tbi
                ]}
        }
    else {
     	SPLIT_N_VARIANTS(
            [[id:"nobed"],[]],
            vcf_ch
            )
	    versions = versions.mix(SPLIT_N_VARIANTS.out.versions)

        vcfs = SPLIT_N_VARIANTS.out.vcf
                .flatMap{_meta,f->f}
                .map{f->["${f.name}.tbi",f]}
        tbis = SPLIT_N_VARIANTS.out.tbi
                .flatMap{_meta,f->f}
                .map{f->[f.name,f]}
        vcfs = vcfs.join(tbis)
            .map{_meta,f,tbi->[
                [id:removeCommonSuffixes(f.name)],
                f,
                tbi
                ]}
        }


    grouped_bams = META_TO_BAMS.out.bams.map{_meta,bam,bai->[bam,bai]}
        .flatMap()
        .collect()
        .map{files->[[id:"bams"],files.sort()]}


    GRAPHTYPER_GENOTYPE_SV(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		grouped_bams,
		vcfs
		)
    versions = versions.mix(GRAPHTYPER_GENOTYPE_SV.out.versions)

    BCFTOOLS_CONCAT(
        GRAPHTYPER_GENOTYPE_SV.out.vcf.map{_meta,vcf,tbi->[vcf,tbi]}
            .flatMap()
            .collect()
            .map{files->[[id:"graphtyper"],files.sort()]}
        )
    versions = versions.mix(BCFTOOLS_CONCAT.out.versions)

    
    AGGREGATED(
        [[id:"nobed"],[]],
        [[id:"nosamples"],[]],
        BCFTOOLS_CONCAT.out.vcf
        )
    versions = versions.mix(AGGREGATED.out.versions)

    README()
	
    runOnComplete(workflow);
    }
	

    
process README {
executor "local"
output:
    path("*.md")
script:
"""
cat << '__EOF__' > README.md

# graphtyper

variants of the initial vcf file are  re-genotyped using `graphtyper`.

graphtyper produces 3 variants with different model for one original variant (`AGGREGATED,COVERAGE,BREAKEND`).

in the output directory, a VCF 'aggregated.vcf.gz' contains only the variants having `SVMODEL='AGGREGATED'`.

- samplesheet `${params.samplesheet}`
- vcf `${params.vcf}`
- fasta `${params.fasta}`
- initial variants can be split for parallelization using either:
  - jvarkit vcfsplitnvariants: `${params.split_args}`
  - jvarkit vcfcluster: `${params.cluster_args}`

__EOF__
"""
}

