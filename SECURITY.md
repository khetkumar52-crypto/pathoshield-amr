# Security policy

PathoShield is a research-use screening tool that reads genome files you upload.
The Space runs entirely in-memory: uploads and results stay in the session. The
only files the app writes are the reference databases it unpacks at boot and the
temporary report downloads generated per run. Those reports are written to the
container's temp directory, are visible only inside the Space session, and go
away when the Space restarts; they are never shared or stored elsewhere.

## Supported versions

| Version | Support |
|---------|---------|
| 3.0.x   | yes     |
| 2.2.x   | security fixes only |
| < 2.2   | no      |

## Reporting a vulnerability

Please open a private security advisory via GitHub's "Security advisories" tab,
or an issue titled `[security]` with details withheld until acknowledged.
In-memory data handling, the CSV export layer (formula-injection guards), the
input parsers (FASTA/FASTQ/GZip), and the boot-time archive unpacker
(ensure_dbs) are the areas to look at. Include a
minimal reproducing input if you can.
