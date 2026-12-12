# Public data sources

The release uses the following NCBI Gene Expression Omnibus records:

- [GSE151648](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151648)
- [GSE12720](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE12720)
- [GSE15480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15480)
- [GSE43974](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43974)

## Omitted large source matrix

`grid/GSE43974/series_matrix.txt.gz` is not included because its 125,582,693-byte size exceeds GitHub's 100 MB single-file limit. It is a public GEO source file and is not required to read or validate the supplied full-precision result archives.

To regenerate the GSE43974 expression matrix, download:

https://ftp.ncbi.nlm.nih.gov/geo/series/GSE43nnn/GSE43974/matrix/GSE43974_series_matrix.txt.gz

Place the downloaded file at:

```text
grid/GSE43974/series_matrix.txt.gz
```

The source-execution file had this SHA256:

```text
93e349de6b3ad1771af4c51d4bbac842be0adf977bc9e8132e8eac4b3547798b
```

Check the downloaded file before using it as the exact frozen input. GEO records can be updated by their owners or by NCBI. After restoring the matrix, the preparation scripts can regenerate the derived expression matrices needed by the runners.

All other files selected for the release were copied from the validated v38 submission package. The omission and source hash are also recorded in `release_manifest.json`.

## License scope

The MIT License applies to the original code, generated analysis outputs, and documentation in this release. Third-party public datasets, including GEO source records and files, remain subject to their original source terms and are not relicensed by this repository.
