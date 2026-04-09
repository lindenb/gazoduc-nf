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

/*



Available Options
      Basic Input/Output: --inVcf [ENSG00000258992.vcf.gz], --inBgen []
                          --inBgenSample [], --inKgg []
                          --out [K1ca1950aa36b387a9b54702dbe96e3de.rvtests.]
                          --outputRaw
       Specify Covariate: --covar [], --covar-name [], --sex
       Specify Phenotype: --pheno [rvtests.rvtests.ped], --inverseNormal
                          --useResidualAsPhenotype, --mpheno [], --pheno-name []
                          --qtl, --multiplePheno []
        Specify Genotype: --dosage [], --multipleAllele
    Chromosome X Options: --xLabel [], --xParRegion []
           People Filter: --peopleIncludeID [], --peopleIncludeFile []
                          --peopleExcludeID [], --peopleExcludeFile []
             Site Filter: --rangeList [], --rangeFile [], --siteFile []
                          --siteDepthMin [], --siteDepthMax [], --siteMACMin []
                          --annoType []
         Genotype Filter: --indvDepthMin [], --indvDepthMax [], --indvQualMin []
       Association Model: --single [], --burden [], --vt [], --kernel []
                          --meta []
     Family-based Models: --kinship [], --xHemiKinship [], --kinshipEigen []
                          --xHemiKinshipEigen [], --boltPlink []
                          --boltPlinkNoCheck
          Grouping Unit : --geneFile [], --gene [], --setList []
                          --setFile [ENSG00000258992.vcf.gz.setFile], --set []
        Frequency Cutoff: --freqUpper [], --freqLower []
            Missing Data: --impute [], --imputePheno, --imputeCov
    Conditional Analysis: --condition []
     Auxiliary Functions: --noweb [true], --hide-covar, --numThread []
                          --outputID, --help

*/

process RVTESTS_APPLY {
tag "${meta.id}"
label "process_single"
label "array100"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../../conda/rvtests.yml"
input:
    tuple val(meta1), path(pedigree)
    tuple val(meta2), path(vcf),path(idx)
    tuple val(meta ), path(setfile)
output:
    tuple val(meta),path("*.assoc", arity: '0..*'),emit:assoc
    path("versions.yml"),emit:versions
script:
    def args1 = task.ext.args1?: "--burden cmc,zeggini,mb,fp,exactCMC,cmcWald,rarecover,cmat --vt price,analytic --kernel 'skat[nPerm=1000],kbac,skato'"
    def prefix= task.ext.prefix?:"${meta.id}.rvtests"
    def pheno_name = task.ext.pheno_name?:"y1"
"""

mkdir -p TMP

rvtest \\
    --noweb \\
    --numThread "${task.cpus}" \\
    --inVcf "${vcf}" \\
    --setFile "${setfile}" \\
    --pheno "${pedigree}" \\
    --out "${prefix}.out" \\
    --pheno-name ${pheno_name} \\
	${args1} 2> ${prefix}.rvtests.stderr

cat << EOF > versions.yml
${task.process}:
    rvtests:  \$(grep "Program version" "${prefix}.rvtests.stderr"  | cut -d ':' -f 2-)
EOF
"""
stub:
    def prefix= task.ext.prefix?:"${meta.id}.rvtests"
"""
touch versions.yml "${prefix}.assoc"
"""
}
