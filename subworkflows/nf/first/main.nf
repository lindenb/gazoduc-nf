workflow NF_FIRST {
take:
	metadata
	ch
main:
	ch = ch.first()
emit:
	ch
}
