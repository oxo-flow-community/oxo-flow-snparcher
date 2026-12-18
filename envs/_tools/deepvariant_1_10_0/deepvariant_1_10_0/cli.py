"""Console entry points for the conda-installed DeepVariant 1.10.0.

The official DeepVariant release binaries are self-executing Python zipapps
(``make_examples.zip``, ``call_variants.zip``, ``postprocess_variants.zip``,
``vcf_stats_report.zip``, ``runtime_by_region_vis.zip``). They are installed
under ``data/bin`` by ``setup.py`` and run with this environment's Python and
TensorFlow.
"""
import os
import sys

_DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _run_zipapp(name):
    zip_path = os.path.join(_DATA_DIR, "bin", name + ".zip")
    if not os.path.exists(zip_path):
        sys.exit("deepvariant 1.10.0: missing bundled binary %s" % zip_path)
    # DeepVariant 1.10.0 uses the Keras 2 API provided by tf-keras.
    os.environ.setdefault("TF_USE_LEGACY_KERAS", "1")
    os.execv(sys.executable, [sys.executable, zip_path] + sys.argv[1:])


def make_examples():
    _run_zipapp("make_examples")


def call_variants():
    _run_zipapp("call_variants")


def postprocess_variants():
    _run_zipapp("postprocess_variants")


def vcf_stats_report():
    _run_zipapp("vcf_stats_report")


def runtime_by_region_vis():
    _run_zipapp("runtime_by_region_vis")


def run_deepvariant_main():
    os.environ.setdefault("TF_USE_LEGACY_KERAS", "1")
    from . import run_deepvariant

    run_deepvariant.app.run(run_deepvariant.main)
