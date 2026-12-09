BASH=/bin/bash
.PHONY:test tests clean doc schema readme_proc schema2 lint all
%.md: %.xml

all: lint

tests: test
test:
	cd tests && $(MAKE)

lint:
	nextflow lint \
		modules \
		$(addprefix workflows/,vcf.genotyping ultrarares.genotyping rvtests alphagenome.variant_scoring allsv af.freq.gnomad.vs.vcf concordance/concordance.vcf.bam concordance/concordance.bam concordance/concordance.vcf.vcf sv.genotyping delly2 manta regenie ultrarares annotation/svannot annotation/fastannot graphtyper knowledge.base  somalier/somalier.bams wgselect pihat igvreports2 dragen.directory plotcoverage truvari vcfmerge gazoduc-nf/wgsim liftovervcf expansionhunter.denovo expansionhunter indexcov sashimi.encode smoove unmapped bwa gatk/haplotypecaller nfcoreatacseq2hub bam2bedgraph burden.flatten bam2fastq bamstats downsample.bams gazoduc-nf/phylogeny gazoduc-nf/roh bcftools/call gazoduc-nf/ccnv)

schema: src/xsl/metadata2json.xslt
	find ./workflows -type f -name "nextflow_schema.xml" |\
		while read F ; do xsltproc --xinclude src/xsl/metadata2json.xslt "$${F}"  | python3 -m json.tool > "$${F%.xml}.json" ; done

doc:
	source ${HOME}/.bash_profile && \
	micromamba activate NFCORE && \
	find ./workflows -type f -name "nextflow_schema.json"  -exec dirname '{}' ';' |\
		while read DIR ; do nf-core pipelines schema lint "$${DIR}/nextflow_schema.json" && nf-core pipelines schema docs --format markdown -o "$${DIR}/README.md" --force -c 'parameter,description,type,default,required,pattern' "$${DIR}" || true ; done

readme_proc:
	find ./modules -type f -name "meta.xml"  -exec dirname '{}' ';' |\
		while read F ; \
			do \
				xsltproc --xinclude --stringparam path "$$F/meta.xml" --output "$$F/README.md" src/xsl/metadata2md.xslt "$$F/meta.xml" ; \
			done


schema2: workflows/ultrarares/nextflow_schema.x.json

workflows/ultrarares/nextflow_schema.x.json: src/xsl/metadata2json.xslt workflows/ultrarares/nextflow_schema.xml
	xsltproc --xinclude $<  $(word 2,$^) |  python3 -m json.tool > $(addsuffix .tmp,$@)
	mv $(addsuffix .tmp,$@) $@


clean:
	rm -rf tests-output tests/.nextflow
