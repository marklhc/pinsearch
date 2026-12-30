## R CMD check results

0 errors | 0 warnings | 0 notes

This is a new release (0.1.8) of the existing package pinsearch.

Changes since 0.1.7:
- Internal only: model information is now read through lavaan's public
  API (`lavNames()`, `lavInspect()`) instead of internal S4 slots, as
  suggested by the lavaan maintainer. No user-facing changes.
