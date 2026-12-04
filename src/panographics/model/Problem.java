package panographics.model;

/** Something worth telling the user about the pangenome. {@code hap} / {@code site} point at the culprit, or -1. */
public record Problem(boolean error, String message, int hap, int site) {}
