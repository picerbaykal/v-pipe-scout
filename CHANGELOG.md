# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased] - proposed 0.6.0-beta

### Added
- **Abundance & Co-occurrence page**: variant shares over time per city for a panel you define (LolliPop, Covvfit), and a check of which lineages the reads show, inside and outside the panel. Four steps: set up, abundance, lineages (lineage search, cross-check, one tree for all cities), evidence for one lineage. Documentation: `docs/ABUNDANCE_COOCCURRENCE.md`.
- **Nextstrain clade tags** in the tree, with "new" for a clade named after the repository's tree file was built.
- **Running-time estimate** under the Run button, from measured times; a new run cancels the unfinished tasks of the run before.
- **Retry on the data server**: the request for sampling dates is tried up to 3 times; a failed task names its cause.

### Changed
- **Page loading**: each page is loaded separately, so a page that fails to import shows its own error and the other pages keep working.
- **Sidebar**: new symbols for "Abundance & Co-occurrence" and "Primer & Probe Checker".
- **Home**: the feature list names the pages the tool has now.

### Removed
- **Old pages** removed from the sidebar: resistance mutations, dynamic mutation heatmaps, untracked mutations, region explorer.
- **Variant Abundances** removed from the sidebar (its code is kept); the Abundance & Co-occurrence page covers it.

### Notes
- Rebuild the containers after updating (`docker compose up -d --build`): new packages.

## [0.5.0-beta] - 2025-12-03

### Added
- **Advanced Query Support**: Enabled custom advanced queries with Boolean logic (`AND`, `OR`, `NOT`) and N-of filtering (`[3-of: ...]`) in the Co-occurrence page.
- **Multi-location Heatmap**: Replaced line plots with a heatmap visualization for better comparison of mutation frequencies across multiple locations over time.
- **Region Explorer Improvements**: Added filtering for wildtype/no-data mutations and defaults to skipping empty dates.
- **Auto-restart**: Enabled auto-restart policy for containers in `docker-compose.yml`.

### Changed
- **Co-occurrence Page**: Renamed URL state key from `complex` to `coocurrences` (with backward compatibility).
- **Coverage Definition**: Refactored coverage logic to use intersection-based coverage (non-N at all specified positions) for more accurate representation.
