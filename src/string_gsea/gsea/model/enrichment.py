# pyright: reportUnknownMemberType=false
"""STRING-DB side of the GSEA model: run parameters, the long STRING table and TSV parsers."""

from __future__ import annotations

import re
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import polars as pl
from protsea.enrichment import CategoryGSEA, GSEAResult, MultiCategoryGSEA, TermGSEA
from protsea.json_boundary import required_integer, required_number, required_string
from protsea.ranks import GeneHit, GenePool, JsonObject, RankList

from string_gsea.gsea.model.ranks import RankListCollection


@dataclass(frozen=True, slots=True)
class RunMetadata:
    """Parameters used for a STRING GSEA run.

    Captures everything needed to understand how results were produced,
    excluding sensitive fields (api_key).
    """

    workunit_id: str
    species: int
    fdr: float
    ge_enrichment_rank_direction: int
    caller_identity: str
    api_base_url: str

    def to_dict(self) -> JsonObject:
        return {
            "workunit_id": self.workunit_id,
            "species": self.species,
            "fdr": self.fdr,
            "ge_enrichment_rank_direction": self.ge_enrichment_rank_direction,
            "caller_identity": self.caller_identity,
            "api_base_url": self.api_base_url,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> RunMetadata:
        return cls(
            workunit_id=required_string(data.get("workunit_id"), "workunit_id"),
            species=required_integer(data.get("species"), "species"),
            fdr=required_number(data.get("fdr"), "fdr"),
            ge_enrichment_rank_direction=required_integer(
                data.get("ge_enrichment_rank_direction"), "ge_enrichment_rank_direction"
            ),
            caller_identity=required_string(data.get("caller_identity"), "caller_identity"),
            api_base_url=required_string(data.get("api_base_url"), "api_base_url"),
        )


def to_polars_long(result: GSEAResult) -> pl.DataFrame:
    """Convert to long-format Polars DataFrame matching STRING TSV schema.

    Produces one row per term (across all contrasts and categories) with
    the original STRING TSV columns reconstructed from the typed models,
    plus computed columns: directionNR, num_contrasts.
    """
    rows: list[dict[str, object]] = []
    for contrast_name, mc in result.data.items():
        for cat_name, cat in mc.categories.items():
            pool = cat.gene_pool
            for term in cat.terms:
                # Reconstruct comma-separated protein columns from gene pool
                pids = list(term.gene_ids)
                hits = [pool.get(pid) for pid in pids]
                rows.append(
                    {
                        "contrast": contrast_name,
                        "category": cat_name,
                        "termID": term.term_id,
                        "termDescription": term.description,
                        "enrichmentScore": term.enrichment_score,
                        "direction": term.direction,
                        "falseDiscoveryRate": term.fdr,
                        "method": term.method,
                        "genesMapped": term.genes_mapped,
                        "genesInSet": term.genes_in_set,
                        "proteinIDs": ",".join(pids),
                        "proteinLabels": ",".join(
                            h.label if h else pid for pid, h in zip(pids, hits, strict=True)
                        ),
                        "proteinInputLabels": ",".join(
                            h.input_label if h else pid for pid, h in zip(pids, hits, strict=True)
                        ),
                        "proteinInputValues": ",".join(
                            str(h.input_value) if h else "" for h in hits
                        ),
                        "proteinRanks": ",".join(str(h.rank) if h else "" for h in hits),
                    }
                )

    df = pl.DataFrame(rows)
    # Add directionNR
    df = df.with_columns(
        pl.when(pl.col("direction") == "top")
        .then(1)
        .when(pl.col("direction") == "bottom")
        .then(-1)
        .otherwise(0)
        .alias("directionNR")
    )
    # Add num_contrasts
    grouped = df.group_by(["category", "termID"]).agg(pl.count("contrast").alias("num_contrasts"))
    df = df.join(grouped, on=["category", "termID"], how="inner")
    return df


def _split_protein_labels(raw: str) -> list[str]:
    """Split comma-separated proteinLabels, protecting embedded commas.

    Some protein labels contain commas followed by 1-2 digits (e.g. "HIST1H2BK,1").
    These are protected during splitting.
    """
    protected = re.sub(r",(\d{1,2},)", r"§COMMA§\1", raw)
    parts = protected.split(",")
    return [p.replace("§COMMA§", ",") for p in parts]


def _build_gene_pool(df: pl.DataFrame) -> GenePool:
    """Build a shared gene pool from all rows in a contrast's DataFrame."""
    entries: dict[str, GeneHit] = {}
    for row in df.iter_rows(named=True):
        protein_ids = row["proteinIDs"].split(",")
        labels = _split_protein_labels(row["proteinLabels"])
        input_labels = row["proteinInputLabels"].split(",")
        input_values = row["proteinInputValues"].split(",")
        ranks = row["proteinRanks"].split(",")

        for pid, label, ilabel, ival, rank in zip(
            protein_ids, labels, input_labels, input_values, ranks, strict=True
        ):
            if pid not in entries:
                entries[pid] = GeneHit(
                    protein_id=pid,
                    label=label.strip(),
                    input_label=ilabel.strip(),
                    input_value=float(ival),
                    rank=int(float(rank)),
                )
    return GenePool(entries=entries)


def _parse_category_group(
    df: pl.DataFrame, contrast: str, category: str, gene_pool: GenePool
) -> CategoryGSEA:
    """Build a CategoryGSEA from rows for one category, using a shared gene pool."""
    terms: list[TermGSEA] = []

    for row in df.iter_rows(named=True):
        protein_ids = row["proteinIDs"].split(",")
        terms.append(
            TermGSEA(
                term_id=row["termID"],
                category=category,
                description=row["termDescription"],
                enrichment_score=float(row["enrichmentScore"]),
                direction=row["direction"],
                fdr=float(row["falseDiscoveryRate"]),
                method=row["method"],
                genes_mapped=int(row["genesMapped"]),
                genes_in_set=int(row["genesInSet"]),
                gene_ids=tuple(protein_ids),
            )
        )

    return CategoryGSEA(
        category=category,
        contrast=contrast,
        gene_pool=gene_pool,
        terms=tuple(terms),
    )


def _parse_gsea_df(
    df: pl.DataFrame,
    contrast: str,
    categories: set[str] | None = None,
) -> tuple[dict[str, CategoryGSEA], GenePool]:
    """Core parsing logic: DataFrame → (dict of CategoryGSEA, shared gene pool).

    Builds one shared gene pool from all rows (all categories), then
    passes it to each category. The gene pool is returned alongside the
    categories so it can be owned at the contrast level — a contrast with
    no enriched terms yields an empty category dict but a valid gene pool.
    """
    gene_pool = _build_gene_pool(df)

    if categories is not None:
        df = df.filter(pl.col("category").is_in(list(categories)))

    result: dict[str, CategoryGSEA] = {}
    for cat_name, cat_df in df.group_by("category"):
        name = cat_name[0]
        result[name] = _parse_category_group(cat_df, contrast, name, gene_pool)

    return result, gene_pool


def parse_gsea_tsv(
    path: Path,
    *,
    contrast: str | None = None,
    categories: set[str] | None = None,
) -> tuple[dict[str, CategoryGSEA], GenePool]:
    """Parse a single-contrast STRING-DB GSEA TSV into CategoryGSEA objects.

    Args:
        path: Path to the TSV file (one contrast).
        contrast: Override contrast name. Default: the TSV filename.
        categories: If provided, only parse these categories. None means all.

    Returns:
        A ``(categories, gene_pool)`` tuple: the categories dict keyed by
        category name, and the shared gene pool for the contrast.
    """
    df = pl.read_csv(path, separator="\t")
    if contrast is None:
        contrast = Path(path).name
    return _parse_gsea_df(df, contrast, categories)


def parse_gsea_tsv_from_string(
    content: str,
    *,
    contrast: str,
    categories: set[str] | None = None,
) -> tuple[dict[str, CategoryGSEA], GenePool]:
    """Parse a single-contrast STRING-DB GSEA TSV from a string.

    Same as ``parse_gsea_tsv`` but reads from an in-memory string
    instead of a file path.

    Args:
        content: TSV content as a string.
        contrast: Contrast name for the parsed categories.
        categories: If provided, only parse these categories. None means all.

    Returns:
        A ``(categories, gene_pool)`` tuple: the categories dict keyed by
        category name, and the shared gene pool for the contrast.
    """
    import io

    df = pl.read_csv(io.StringIO(content), separator="\t")
    return _parse_gsea_df(df, contrast, categories)


def parse_rank_file(path: Path, *, contrast: str | None = None) -> RankList:
    """Parse a .rnk file (space/tab-separated: input_label score, no header)."""
    entries: dict[str, float] = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            entries[parts[0]] = float(parts[1])
    if contrast is None:
        contrast = path.stem
    return RankList(contrast=contrast, entries=entries)


def parse_gsea_tsv_dir(
    directory: Path,
    *,
    categories: set[str] | None = None,
) -> GSEAResult:
    """Parse all *_results.tsv files in a directory into a GSEAResult.

    Args:
        directory: Directory containing one TSV per contrast.
        categories: If provided, only parse these categories. None means all.

    Returns:
        GSEAResult with one MultiCategoryGSEA per contrast.
    """
    tsv_files = sorted(directory.glob("*_results.tsv"))
    if not tsv_files:
        raise FileNotFoundError(f"No *_results.tsv files found in {directory}")

    # Match rank files to contrasts by name prefix
    rnk_by_stem = {p.stem: p for p in directory.glob("*.rnk")}

    data: dict[str, MultiCategoryGSEA] = {}
    rank_lists: dict[str, RankList] = {}
    for tsv_path in tsv_files:
        contrast = tsv_path.name
        cat_dict, gene_pool = parse_gsea_tsv(tsv_path, contrast=contrast, categories=categories)
        data[contrast] = MultiCategoryGSEA(
            contrast=contrast, gene_pool=gene_pool, categories=cat_dict
        )

        # e.g. "Bait_NCP_pUbT12_results.tsv" → stem "Bait_NCP_pUbT12_results" → strip "_results"
        rnk_stem = tsv_path.stem.removesuffix("_results")
        if rnk_stem in rnk_by_stem:
            rank_lists[contrast] = parse_rank_file(rnk_by_stem[rnk_stem], contrast=contrast)

    return GSEAResult(data=data, rank_lists=rank_lists)


def parse_gsea_results(
    rank_lists: RankListCollection,
    tsv_content: dict[tuple[str, str], str],
    *,
    metadata: RunMetadata | None = None,
    links: dict[str, str] | None = None,
    categories: set[str] | None = None,
) -> GSEAResult:
    """Build a GSEAResult from in-memory downloaded TSV content.

    Args:
        rank_lists: The submitted rank lists (for mapping efficiency).
        tsv_content: Dict mapping ``(analysis, contrast)`` to TSV text,
            as downloaded by the injected GSEA gateway.
        metadata: Optional run parameters (config, workunit_id, species).
        categories: If provided, only parse these categories.

    Returns:
        GSEAResult with one MultiCategoryGSEA per contrast.
    """
    data: dict[str, MultiCategoryGSEA] = {}
    rl_dict: dict[str, RankList] = {}

    for (_analysis, contrast), tsv_text in tsv_content.items():
        contrast_key = f"{contrast}_results.tsv"
        cat_dict, gene_pool = parse_gsea_tsv_from_string(
            tsv_text, contrast=contrast_key, categories=categories
        )
        data[contrast_key] = MultiCategoryGSEA(
            contrast=contrast_key, gene_pool=gene_pool, categories=cat_dict
        )

        if contrast in rank_lists:
            rl = rank_lists[contrast]
            rl_dict[contrast_key] = RankList(contrast=contrast_key, entries=rl.entries)

    return GSEAResult(
        data=data,
        rank_lists=rl_dict,
        metadata=None if metadata is None else metadata.to_dict(),
        links=links,
    )
