"""STRING-GSEA side of the ranked input: rank list collections and the STRING rank format."""

from __future__ import annotations

import random
from collections.abc import ItemsView, Iterator, KeysView, ValuesView

import polars as pl
from protsea.ranks import RankList


def to_rnk_string(rank_list: RankList) -> str:
    """Tab-separated rank string (no header), for the STRING API and .rnk files."""
    return "\n".join(f"{label}\t{score}" for label, score in rank_list.entries.items()) + "\n"


def sample_identifiers(rank_list: RankList, nr: int = 10) -> list[str]:
    """Return up to *nr* randomly sampled identifiers, for species detection."""
    keys = list(rank_list.entries.keys())
    return random.sample(keys, min(nr, len(keys)))


def rank_list_from_polars(df: pl.DataFrame, *, contrast: str) -> RankList:
    """Build a rank list from a 2-column DataFrame (identifier, score)."""
    entries = dict(
        zip(
            df.get_column(df.columns[0]).to_list(),
            df.get_column(df.columns[1]).cast(pl.Float64).to_list(),
            strict=True,
        )
    )
    return RankList(contrast=contrast, entries=entries)


class RankListCollection:
    """Ranked gene lists for one analysis type across multiple contrasts.

    - ``analysis``: the filtering strategy that produced these lists, e.g.
      ``"pep_2_no_imputed"`` (≥2 peptides, no imputed), ``"pep_1"`` (all
      peptides), or ``"from_rnk"`` (raw .rnk file input).
    - Each ``RankList`` inside represents one biological contrast.

    Supports dict-like lookup by contrast name and iteration over
    ``RankList`` values.
    """

    def __init__(self, analysis: str, rank_lists: list[RankList]) -> None:
        self.analysis = analysis
        self._data: dict[str, RankList] = {}
        for rl in rank_lists:
            self._data[rl.contrast] = rl

    def add(self, rl: RankList) -> None:
        self._data[rl.contrast] = rl

    # --- dict-like interface ---------------------------------------------------

    def __getitem__(self, contrast: str) -> RankList:
        return self._data[contrast]

    def __contains__(self, contrast: str) -> bool:
        return contrast in self._data

    def __len__(self) -> int:
        return len(self._data)

    def __iter__(self) -> Iterator[RankList]:
        return iter(self._data.values())

    def items(self) -> ItemsView[str, RankList]:
        """Yields (contrast_name, RankList) pairs."""
        return self._data.items()

    def values(self) -> ValuesView[RankList]:
        return self._data.values()

    def keys(self) -> KeysView[str]:
        """Yields contrast names."""
        return self._data.keys()

    # --- accessors ------------------------------------------------------------

    @property
    def contrasts(self) -> list[str]:
        """All contrast names."""
        return sorted(self._data.keys())

    def first(self) -> RankList:
        """Return the first RankList (useful for species-detection fallback)."""
        return next(iter(self._data.values()))
