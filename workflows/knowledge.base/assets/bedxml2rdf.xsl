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



<xsl:output method="xml" encoding="UTF-8" indent="yes"/>
<xsl:include href="dict2rdf.xsl"/>

<!--===========================================================================-->

<xsl:template match="/">
	<rdf:RDF>
	<xsl:apply-templates select="bed"/>
	</rdf:RDF>
</xsl:template>

<!--===========================================================================-->

<xsl:template match="bed">
	<xsl:apply-templates select="header/dictionary"/>
	<xsl:apply-templates select="body/rec"/>
</xsl:template>


<!--===========================================================================-->

<xsl:template match="rec" >
<u:BedEntry>
<u:chromosome>
<xsl:attribute name="rdf:resource">
	<xsl:text>&u;build/</xsl:text>
	<xsl:value-of select="/bed/header/dictionary/@build"/>
	<xsl:text>/</xsl:text>
	<xsl:value-of select="@contig"/>
</xsl:attribute>
</u:chromosome>
<u:start rdf:datatype="&xsd;int"><xsl:value-of select="@start"/></u:start>
<u:end rdf:datatype="&xsd;int"><xsl:value-of select="@end"/></u:end>
<xsl:apply-templates select="*" mode="columns"/>
</u:BedEntry>
</xsl:template>
<!--===========================================================================-->

<xsl:template match="*" mode="columns">
<xsl:variable name="q">
	<xsl:text>u:</xsl:text>
	<xsl:value-of select="local-name(.)"/>
</xsl:variable>

<xsl:element name="{$q}">
<xsl:value-of select="."/>
</xsl:element>

</xsl:template>

</xsl:stylesheet>
