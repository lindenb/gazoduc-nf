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
include { verify                    } from '../../../modules/utils/functions.nf'
include { isBlank                   } from '../../../modules/utils/functions.nf'
include { BCFTOOLS_QUERY_SAMPLES    } from '../../../modules/bcftools/query.samples'

workflow META_TO_PED{
take:
	metadata
	limit_samples// [meta,sample_file] limit to those samples, could be a vcf or a text file
	metas
main:
	versions = channel.empty()

	ch1 = limit_samples.branch{_meta,file->
		vcf: file.name.endsWith(".vcf") || file.name.endsWith(".vcf.gz") || file.name.endsWith(".bcf")
		txt : true
		}

	BCFTOOLS_QUERY_SAMPLES(ch1.vcf)
	versions = versions.mix(BCFTOOLS_QUERY_SAMPLES.out.versions)

	kee_samples_ch = BCFTOOLS_QUERY_SAMPLES.out.samples.map{_meta,f->f}.splitText()
		.mix(ch1.txt.map{_meta,f->f}.splitText())
		.filter{line->!line.startsWith("#") && !line.trim().isEmpty()}
		.map{s->s.trim()}
		.collectFile(name:"keep_samples.txt",newLine:true,sort:true)
		.map{f->[metadata,f]}
		.ifEmpty([["id:no_keep_samples"],[]])

	meta_as_tsv = metas
			.map{t->
			[ /* weird bug, if I don't use quote, just it?:something, it doesn't work... */
			"${t.id?:(t.sample?:"")}",
			"${t.father?:""}",
			"${t.mother?:""}",
			"${t.sex?:""}",
			"${t.status?:""}",
			"${t.collection?:(t.population?:"")}"
			]}
		.map{t->t.join("\t")}
		.collectFile(name:"pedigree_data.tsv",newLine:true,sort:true)
		.map{f->[metadata,f]}

	MAKE_PED(
		metadata,
		kee_samples_ch,
		meta_as_tsv
		)
	versions = versions.mix(MAKE_PED.out.versions)
	
	cases = MAKE_PED.out.cases.ifEmpty([[id:"no.cases"],[]])
	controls = MAKE_PED.out.controls.ifEmpty([[id:"no.controls"],[]])
	pedigree = MAKE_PED.out.ped.ifEmpty([[id:"nojvarkitped"],[]])
	sample2collection = MAKE_PED.out.sample2col.ifEmpty( [[id:"nosn2col"],[]])
	sample2group = MAKE_PED.out.sample2group.ifEmpty( [[id:"nosn2group"],[]])
	pedigree_gatk  = MAKE_PED.out.gatk.ifEmpty( [[id:"nogatkped"],[]]).toSortedList().map{array->array[0]}
	sample2status = MAKE_PED.out.sample2status.ifEmpty( [[id:"nosample2status"],[]])
	males = MAKE_PED.out.males.ifEmpty([[id:"no.males"],[]])
	females = MAKE_PED.out.females.ifEmpty([[id:"no.females"],[]])
	plink_fam = MAKE_PED.out.plink_fam.ifEmpty([[id:"no.plink_fam"],[]])
	all_samples  = MAKE_PED.out.all_samples.ifEmpty([[id:"no.all_samples"],[]])
	rvtests_ped =  MAKE_PED.out.rvtests_ped

	MAKE_DEFAULT_SELECT_CODE(cases,controls)
	versions = versions.mix(MAKE_DEFAULT_SELECT_CODE.out.versions)
	select_code = MAKE_DEFAULT_SELECT_CODE.out.select_code.ifEmpty([[id:"no.code"],[]])
	
emit:
	cases = cases
	controls = controls
	pedigree = pedigree
	pedigree_gatk = pedigree_gatk
	plink_fam = plink_fam
	all_samples = all_samples
	sample2collection = sample2collection
	sample2group = sample2group
	sample2status = sample2status
	males = males
	females = females
	rvtests_ped = rvtests_ped
	select_code = select_code
	versions
	multiqc = channel.empty()
}

process MAKE_PED {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/multiqc.yml"
input:
	val(meta)
	tuple val(meta2),path(keep_samples)
	tuple val(meta1),path(samples_metadata)
output:
	tuple val(meta),path("*.pedigree4gatk.ped"),optional:true,emit:gatk
	tuple val(meta),path("*.jvarkit.ped"),optional:true,emit:ped
	tuple val(meta),path("*.males.txt"),optional:true,emit:males
	tuple val(meta),path("*.females.txt"),optional:true,emit:females
	tuple val(meta),path("*.cases.txt"),optional:true,emit:cases
	tuple val(meta),path("*.controls.txt"),optional:true,emit:controls
	tuple val(meta),path("*.sample2collection.tsv"),optional:true,emit:sample2col
	tuple val(meta),path("*.sample2group.tsv"),optional:true,emit:sample2group
	tuple val(meta),path("*.sample2status.tsv"),optional:true,emit:sample2status
	tuple val(meta),path("*.plink.fam"),optional:true,emit:plink_fam
	tuple val(meta),path("*.all_samples.txt"),optional:true,emit:all_samples
	tuple val(meta),path("*.rvtests.ped"),optional:true,emit:rvtests_ped
	path("versions.yml"),emit:versions
script:

	def prefix= task.ext.prefix?:"${meta.id?:""}"
	verify(prefix!=null && !isBlank(prefix.toString()),"${task.process} meta.id must be defined")
"""
mkdir -p TMP
sort -T TMP -t '\t' -k1,1 "${samples_metadata}" --unique > raw.ped

if ${keep_samples?true:false}
then
	sort -T TMP "${keep_samples}" | uniq  > TMP/jeter1.txt
	join -t '\t' -o '2.1,2.2,2.3,2.4,2.5,2.6' -1 1 -2 1  TMP/jeter1.txt raw.ped  > TMP/jeter2.txt
	mv TMP/jeter2.txt raw.ped
fi

python3 ${moduleDir}/ped.py raw.ped > /dev/null

for F in males.txt females.txt cases.txt controls.txt sample2collection.tsv sample2group.tsv pedigree4gatk.ped sample2status.tsv jvarkit.ped plink.fam all_samples.txt rvtests.ped
do
	if test ! -s "\${F}"
	then
		rm -fv "\${F}"
	else
		mv -v "\${F}" "${prefix}.\${F}"
	fi
done

cat << EOF > versions.yml
${task.process}:
	python: todo
EOF
"""

stub:
	def prefix= task.ext.prefix?:"${meta.id?:""}"
	verify(prefix!=null && !isBlank(prefix.toString()),"${task.process} meta.id must be defined")
"""
for F in males.txt females.txt cases.txt controls.txt sample2collection.tsv pedigree4gatk.ped sample2group.tsv sample2status.tsv jvarkit.ped plink.fam
do
	touch "${prefix}.\${F}"
done
touch versions.yml
"""
}


process MAKE_DEFAULT_SELECT_CODE {
executor "local"
input:
	tuple val(meta1),path(cases)
	tuple val(meta2),path(ctrls)
output:
	tuple val(meta1),path("default.select.code"),emit:select_code
	path("versions.yml"),emit:versions
script:
"""
echo 'return true;' > default.select.code

if test -s "${cases?:"NO_CASES"}" && test -s ${ctrls?:"NO_CTRL"}
then

	echo 'final Set<String> cases = new HashSet<>(Arrays.asList(' > jeter.code

	sed 's/^/"/;s/\$/"/' '${cases}' | paste -sd ',' >> jeter.code

	echo '));' >> jeter.code


	echo 'final Set<String> controls = new HashSet<>(Arrays.asList(' >> jeter.code

	sed 's/^/"/;s/\$/"/' '${ctrls}' | paste -sd ',' >> jeter.code

	echo '));' >> jeter.code

cat << '__EOF__' >>  jeter.code
for(Genotype g: variant.getGenotypes()) {
        final boolean has_alt = g.hasAltAllele();
        if(!has_alt &&  cases.contains(g.getSampleName())) return false;
        if( has_alt &&  controls.contains(g.getSampleName())) return false;
        }
return true;
__EOF__

mv jeter.code default.select.code

fi


touch versions.yml
"""
stub:
"""
echo 'return true;' > default.select.code
touch versions.yml
"""
}
