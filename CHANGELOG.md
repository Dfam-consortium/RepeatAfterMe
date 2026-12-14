# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## 1.0.2 - 2026-12-14
### Breaking Changes
- None
### Added
- Bumped to dfam-lib 0.3.0 (rmblast 3.2.0)
### Fixed
- None
### Removed
- None
### Known Issues
- None

## 1.0.1 - 2026-11-4
### Breaking Changes
- None
### Added
- Bumped to dfam-lib 0.2.5
### Fixed
- None
### Removed
- None
### Known Issues
- None

## 1.0.0 - 2026-10-20
### Breaking Changes
- None
### Added
### Fixed
- Neighbor-gap handling: when two ranges sit next to each other on the same 
  strand, the previous version was meant to split the gap between them at 
  the midpoint. That test compared char* pointers and could never be true, 
  so it never ran.  Extension always runs in two fixed passes, right then 
  left, so of two same-strand neighbors only one can grow into the gap 
  between them during the right pass.  This version lets that copy use the 
  whole gap, and the neighbor's left extension then stops where it ended. 
  The result is deterministic. 
  Extensions can now run longer than before (e.g. ce10-fam2 under Refiner 
  parameters extends 193 bp left where the previous version stopped at 131).
- Right-extension line wrapping in -cons: The previous version wrapped the 
  right-extension sequence at 80 columns, but measured from the start of 
  the left extension.  Lines in that block came out at uneven lengths. This 
  version wraps the block cleanly at 80 columns, and since Refiner strips 
  whitespace, its results are unaffected.
- anchor_range in -outtsv: The previous version left out the subsequence 
  offset and didn't swap the coordinates for minus-strand ranges, so the 
  TSV disagreed with its own stdout report.  This version writes the same 
  1-based anchor coordinates the stdout report shows.
### Removed
- None
### Known Issues
- When neighboring copies on the minus strand extend toward each other, the 
  second can reuse 2 bp the first already took.  Refiner merges overlapping 
  ranges, so in tandem arrays seeded on the minus strand several copies can 
  be merged into one sequence.  


