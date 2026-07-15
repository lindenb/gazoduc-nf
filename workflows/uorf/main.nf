nextflow.enable.dsl=2
include {UORF} from '../../subworkflows/uorf'

workflow {
	genome = channel.of(file(params.fasta), file(params.fai), file(params.dict)).collect();
	UORF(genome,channel.fromPath(params.vcf),file(params.bed),file(params.samples))
	}
