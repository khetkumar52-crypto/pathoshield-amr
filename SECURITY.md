# Security policy

PathoShield is a research-use screening tool that reads genome files you upload.
The Space runs entirely in-memory: uploads and results stay in the session and
are not written to disk by the app.

## Supported versions

| Version | Support |
|---------|---------|
| 2.2.x   | yes     |
| 2.1.x   | security fixes only |
| < 2.1   | no      |

## Reporting a vulnerability

Please open a private security advisory via GitHub's "Security advisories" tab,
or an issue titled `[security]` with details withheld until acknowledged.
In-memory data handling, the CSV export layer (formula-injection guards), and
the input parsers (FASTA/FASTQ/GZip) are the areas to look at. Include a
minimal reproducing input if you can.
