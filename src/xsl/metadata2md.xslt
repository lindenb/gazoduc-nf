<?xml version="1.0" encoding="UTF-8"?>
<xsl:stylesheet
        version="1.0"
        xmlns:xsl="http://www.w3.org/1999/XSL/Transform"
	xmlns:d="http://exslt.org/dates-and-times"
 >
<xsl:output method="text" encoding="UTF-8" />

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="/">

<xsl:apply-templates select="schema|process"/>

</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="process">
<xsl:text># </xsl:text><xsl:apply-templates select="@name"/>
<xsl:text>
</xsl:text>
<xsl:apply-templates select="description"/>
<xsl:text>

## INPUTS

</xsl:text>
<xsl:apply-templates select="input" mode="input1"/>
<xsl:text>

## OUTPUTS

</xsl:text>
<xsl:apply-templates select="output" mode="output1"/>
<xsl:text>

## TOOLS

</xsl:text>

<xsl:apply-templates select="tools" />


<xsl:text>

## Authors

  * Pierre Lindenbaum PhD 

</xsl:text>

</xsl:template>
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->


<xsl:template match="schema">

<xsl:text># </xsl:text><xsl:apply-templates select="@name"/>
<xsl:text>
</xsl:text>

<xsl:if test="@description">
<xsl:text>
</xsl:text>
<xsl:value-of select="@description"/>
<xsl:text>
</xsl:text>
</xsl:if>

<xsl:if test="mermaid">

<xsl:text>

## Workflow

```mermaid
</xsl:text>
<xsl:value-of select="mermaid"/>
<xsl:text>
```
</xsl:text>

</xsl:if>

<xsl:apply-templates select="description"/>
<xsl:apply-templates select="params"/>

<xsl:text>

## Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline.
Fortunately, nextflow  some freedom to users to insert additional parameters that the pipeline does not include by default.


## Credits

 * Pierre Lindenbaum

## Contributions and Support

If you would like to contribute to this pipeline, please submit a pull-request
</xsl:text>


   <xsl:if test="function-available('d:date-time')">
       <xsl:text>
This documentation was generated on : </xsl:text>
        <xsl:value-of select="d:date-time()"/>
<xsl:text>.
</xsl:text>
   </xsl:if>


</xsl:template>
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="description">
<xsl:text>
</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>
</xsl:text>
</xsl:template>
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->


<xsl:template match="params">
<xsl:text>

## Parameters

</xsl:text>
<xsl:apply-templates select="section"/>
<xsl:if test="param">
        <xsl:apply-templates select="param" mode="list"/>
</xsl:if>
<xsl:text>
</xsl:text>
</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->


<xsl:template match="section">
<xsl:text>

### </xsl:text>
<xsl:apply-templates select="@name"/>
<xsl:text>
</xsl:text>

<xsl:apply-templates select="description"/>
<xsl:apply-templates select="help_text"/>


<xsl:text>
| Name | Required |Type | Help |
|======|==========|=====|======|
</xsl:text>

<xsl:apply-templates select="param" mode="table"/>
<xsl:text>

</xsl:text>
<xsl:apply-templates select="param" mode="list"/>


<xsl:text>
</xsl:text>

</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="param" mode="table">
<xsl:text>| `--</xsl:text>
<xsl:apply-templates select="@name"/>
<xsl:text>` | </xsl:text>
<xsl:apply-templates select="@required"/>
<xsl:text> | </xsl:text>
<xsl:apply-templates select="type"/>
<xsl:text> | </xsl:text>
<xsl:apply-templates select="help_text"/>
<xsl:text> |
</xsl:text>
</xsl:template>
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="param" mode="list">
<xsl:text>`--</xsl:text>
<xsl:apply-templates select="@name"/>
<xsl:text>` : </xsl:text>

<xsl:if test="@required='true'">
<xsl:text>**required**</xsl:text>
</xsl:if>


<xsl:choose>
<xsl:when test="type">
<xsl:text> (</xsl:text>
<xsl:apply-templates select="type"/>
<xsl:text>)</xsl:text>
</xsl:when>
<xsl:when test="@type">
<xsl:text> (</xsl:text>
<xsl:apply-templates select="@type"/>
<xsl:text>)</xsl:text>
</xsl:when>
</xsl:choose>


<xsl:if test="pattern">
<xsl:text>
&#xA0;&#xA0;&#xA0;&#xA0;Pattern : `</xsl:text>
<xsl:apply-templates select="pattern"/>
<xsl:text>`
</xsl:text>
</xsl:if>

<xsl:text>
&#xA0;&#xA0;&#xA0;&#xA0;</xsl:text>
<xsl:apply-templates select="description"/>

<xsl:if test="help_text">
<xsl:text>
</xsl:text>
<xsl:apply-templates select="help_text"/>
<xsl:text>
</xsl:text>
<xsl:apply-templates select="help_text"/>
</xsl:if>

<xsl:text>
</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="code">
<xsl:text>`</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>`</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="b">
<xsl:text>**</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>**</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="dl">
<xsl:text>
</xsl:text>
<xsl:apply-templates select="*"/>
<xsl:text>
</xsl:text>
</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="dt">
<xsl:text> **</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>** </xsl:text>
</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="dd">
<xsl:text>
</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>
</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="i">
<xsl:text>*</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>*</xsl:text>
</xsl:template>

<xsl:template match="a">

<xsl:choose>
<xsl:when test="@href">
<xsl:text>[</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>](</xsl:text>
<xsl:value-of select="@href"/>
<xsl:text>)</xsl:text>
</xsl:when>

<xsl:otherwise>
<xsl:text>[</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>](</xsl:text>
<xsl:apply-templates select="*|text()"/>
<xsl:text>)</xsl:text>
</xsl:otherwise>

</xsl:choose>

</xsl:template>



<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="tuple|val|path|stdout" mode="input1">
<xsl:text>
| Name | Type | Description | Pattern |
|------|------|-------------|---------|
</xsl:text>
<xsl:apply-templates select="." mode="input2"/>

<xsl:text>
</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<xsl:template match="tuple|val|path|stdout" mode="output1">
<xsl:text>
| Name | Type | Description | Pattern |
|------|------|-------------|---------|
</xsl:text>
<xsl:apply-templates select="." mode="input2"/>

<xsl:text>
</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="tuple" mode="input2">
<xsl:apply-templates select="val|path|stdout" mode="input2"/>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="val" mode="input2">
<xsl:text>| </xsl:text>
<xsl:value-of select="@name"/>
<xsl:text> | Map / metadata | </xsl:text>
<xsl:value-of select="@description"/>
<xsl:text>| `</xsl:text>
<xsl:value-of select="@pattern"/>
<xsl:text>` |
</xsl:text>
</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="stdout" mode="input2">
<xsl:text>| </xsl:text>
<xsl:value-of select="@name"/>
<xsl:text> | stdout | </xsl:text>
<xsl:value-of select="@description"/>
<xsl:text>| `</xsl:text>
<xsl:value-of select="@pattern"/>
<xsl:text>` |
</xsl:text>
</xsl:template>


<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="path" mode="input2">
<xsl:text>| </xsl:text>
<xsl:value-of select="@name"/>
<xsl:text> | path | </xsl:text>
<xsl:value-of select="@description"/>
<xsl:text>| `</xsl:text>
<xsl:value-of select="@pattern"/>
<xsl:text>` |
</xsl:text>
</xsl:template>

<!-- ========================================================================================== -->
<!-- ========================================================================================== -->
<!-- ========================================================================================== -->

<xsl:template match="tools">
<xsl:apply-templates select="tool"/>
</xsl:template>

<xsl:template match="tool">
<xsl:text>  * </xsl:text>
<xsl:value-of select="@name"/>
<xsl:text>
</xsl:text>
</xsl:template>




</xsl:stylesheet>


