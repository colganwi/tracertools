import argparse


def get_parser():
    """Get parser for call_edit_clones script"""
    parser = argparse.ArgumentParser(description="Call clones from shared edits", add_help=False)
    parser.add_argument("--tdata", required=True, help="Input h5td with a character matrix in obsm")
    parser.add_argument("--out", required=True, help="Output CSV of per-cell clone calls")
    parser.add_argument("--key", default="characters", help="obsm key of the character matrix")
    parser.add_argument("--signatures", help="Optional output CSV of clone signatures")
    parser.add_argument("--tdata-out", help="Optional output h5td with the calls added to obs/uns")
    parser.add_argument("--plots", help="Optional directory for QC plots")
    parser.add_argument("--name", default=None, help="Clone name prefix (clones are <name>-C<rank by size>)")
    parser.add_argument("--threads", type=int, default=8, help="Number of numba threads")
    parser.add_argument("--seed", type=int, default=0, help="Random seed")
    parser.set_defaults(func=call_edit_clones)
    return parser


def call_edit_clones(
    tdata, out, key="characters", signatures=None, tdata_out=None, plots=None, name=None, threads=8, seed=0, **kwargs
):
    """Call clones from shared edits and write per-cell calls, signatures and QC plots"""
    from pathlib import Path

    import numba
    import treedata as td

    from tracertools.edit_clones import EditCloneParams, plot_edit_clones
    from tracertools.edit_clones import call_edit_clones as _call

    numba.set_num_threads(threads)
    tdata = td.read_h5td(tdata)
    det = _call(tdata, key=key, params=EditCloneParams(seed=seed), prefix=name, verbose=True, return_details=True)
    print(det["history"].to_string())
    calls = det["calls"]
    calls.index.name = "cellBC"
    calls.to_csv(out)
    if signatures:
        tdata.uns["clone_signatures"].to_csv(signatures, index=False)
    if tdata_out:
        tdata.write_h5td(tdata_out)
    if plots:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        from tracertools.config import set_theme

        set_theme()
        plots = Path(plots)
        plots.mkdir(parents=True, exist_ok=True)
        for fig_name, fig in plot_edit_clones(tdata, key=key).items():
            fig.savefig(plots / f"clone_{fig_name}.png", dpi=200, bbox_inches="tight")
            plt.close(fig)
    sizes = calls.loc[calls.clone.notna(), "clone"].value_counts()
    print(calls.status.value_counts().to_string())
    print(f"{len(sizes)} clones; size quantiles {sizes.quantile([0, 0.25, 0.5, 0.75, 0.9, 1]).to_dict()}")
