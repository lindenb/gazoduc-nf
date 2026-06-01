<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE stylesheet [
<!ENTITY u  "https://umr1087.univ-nantes.fr/rdf/" >
<!ENTITY obo  "http://purl.obolibrary.org/obo/" >
<!ENTITY xsd  "http://www.w3.org/2001/XMLSchema#" >
]>
<xsl:stylesheet
	version="1.0"
	xmlns:obo="&obo;"
	xmlns:xsl="http://www.w3.org/1999/XSL/Transform"
	xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
	xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
	xmlns:foaf="http://xmlns.com/foaf/0.1/"
	xmlns:owl ="http://www.w3.org/2002/07/owl#"
	xmlns:dc="http://purl.org/dc/elements/1.1/"
	xmlns:u="&u;"
 >

<!--===========================================================================-->
<xsl:template match="dictionary">
	<u:Build>
		<xsl:attribute name="rdf:about">
			<xsl:text>&u;build</xsl:text>
			<xsl:value-of select="../@build"/>
		</xsl:attribute>
		<dc:title><xsl:value-of select="@build"/></dc:title>
	</u:Build>
	
	<xsl:apply-templates select="sequence"/>
</xsl:template>

<!--===========================================================================-->

<xsl:template match="sequence" >
<u:Chromosome>
<xsl:attribute name="rdf:about">
	<xsl:text>&u;build/</xsl:text>
	<xsl:value-of select="../@build"/>
	<xsl:text>/</xsl:text>
	<xsl:value-of select="@name"/>
</xsl:attribute>
<dc:title><xsl:value-of select="@name"/></dc:title>
<u:length  rdf:datatype="&xsd;int"><xsl:value-of select="@length"/></u:length>
</u:Chromosome>
</xsl:template>


<!--===========================================================================-->

</xsl:stylesheet>
