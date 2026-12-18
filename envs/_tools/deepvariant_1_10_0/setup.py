#!/usr/bin/env python3
"""Install official DeepVariant 1.10.0 prebuilt binaries and models.

The bioconda ``deepvariant`` 1.10.0 package is wrappers-only (its recipe
comments out the binary/model install), so this repo-local package fetches the
official prebuilt release artifacts from Google's public bucket at environment
build time. Every object URL is pinned to an immutable GCS generation and
verified by size + md5 (see ``deepvariant_1_10_0/artifacts.json``). Nothing is
downloaded at rule runtime; the compute node stays offline.
"""
import atexit
import base64
from concurrent.futures import ThreadPoolExecutor, as_completed
import hashlib
import json
import os
import shutil
import sys
import tempfile
import time
import urllib.request

from setuptools import setup
from setuptools.command.build_py import build_py

try:
    from setuptools.command.build import build
except ImportError:  # older setuptools
    from distutils.command.build import build
from setuptools.command.egg_info import egg_info

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = "deepvariant_1_10_0"

# Keep all build intermediates (including downloaded artifacts) out of the
# repository checkout.
_BUILD_ROOT = tempfile.mkdtemp(prefix="oxo-deepvariant-1.10.0-build-")
atexit.register(shutil.rmtree, _BUILD_ROOT, True)


class _TempEggInfo(egg_info):
    def initialize_options(self):
        super().initialize_options()
        self.egg_base = _BUILD_ROOT


class _TempBuild(build):
    def initialize_options(self):
        super().initialize_options()
        self.build_base = os.path.join(_BUILD_ROOT, "build")


def _verify(dest, obj):
    if not os.path.exists(dest) or os.path.getsize(dest) != obj["size"]:
        return False
    digest = hashlib.md5()
    with open(dest, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return base64.b64encode(digest.digest()).decode() == obj["md5"]


def _download(obj, dest):
    tmp = dest + ".part"
    req = urllib.request.Request(
        obj["url"], headers={"User-Agent": "oxo-flow-deepvariant-installer/1.10.0"}
    )
    digest = hashlib.md5()
    total = 0
    with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
            out.write(chunk)
            total += len(chunk)
    if total != obj["size"]:
        os.remove(tmp)
        raise RuntimeError("%s: size %d != pinned %d" % (obj["path"], total, obj["size"]))
    got = base64.b64encode(digest.digest()).decode()
    if got != obj["md5"]:
        os.remove(tmp)
        raise RuntimeError("%s: md5 %s != pinned %s" % (obj["path"], got, obj["md5"]))
    os.replace(tmp, dest)


def _fetch_obj(version, obj, dest, cache_root=None):
    if cache_root:
        cached = os.path.join(cache_root, obj["path"])
        if _verify(cached, obj):
            sys.stderr.write(
                "deepvariant %s: using cached %s\n" % (version, obj["path"])
            )
            sys.stderr.flush()
            shutil.copyfile(cached, dest)
            return
    last = None
    for attempt in range(1, 4):
        try:
            sys.stderr.write(
                "deepvariant %s: fetching %s (%d bytes)\n"
                % (version, obj["path"], obj["size"])
            )
            sys.stderr.flush()
            _download(obj, dest)
            return
        except Exception as exc:  # retry flaky campus egress
            last = exc
            if attempt == 3:
                raise
            time.sleep(2 * attempt)
    if last is not None and not _verify(dest, obj):
        raise last


class BuildPyWithArtifacts(build_py):
    def run(self):
        super().run()
        data_root = os.path.join(self.build_lib, PKG, "data")
        manifest = json.load(
            open(os.path.join(HERE, PKG, "artifacts.json"), encoding="utf-8")
        )
        pending = []
        for obj in manifest["objects"]:
            dest = os.path.join(data_root, obj["path"])
            os.makedirs(os.path.dirname(dest), exist_ok=True)
            if not _verify(dest, obj):
                pending.append((obj, dest))
        if pending:
            root = os.environ.get("OXO_DV_ARTIFACT_CACHE")
            cache_root = os.path.join(root, manifest["version"]) if root else None
            with ThreadPoolExecutor(max_workers=8) as pool:
                futures = [pool.submit(_fetch_obj, manifest["version"], obj, dest, cache_root) for obj, dest in pending]
                for fut in as_completed(futures):
                    fut.result()


setup(
    name="oxo-deepvariant-1-10-0",
    version="1.10.0",
    description="DeepVariant 1.10.0 prebuilt binaries/models installer for oxo-flow",
    license="BSD-3-Clause",
    packages=[PKG],
    python_requires=">=3.10,<3.11",
    zip_safe=False,
    cmdclass={"build": _TempBuild, "build_py": BuildPyWithArtifacts, "egg_info": _TempEggInfo},
    entry_points={
        "console_scripts": [
            "run_deepvariant = %s.cli:run_deepvariant_main" % PKG,
            "make_examples = %s.cli:make_examples" % PKG,
            "call_variants = %s.cli:call_variants" % PKG,
            "postprocess_variants = %s.cli:postprocess_variants" % PKG,
            "vcf_stats_report = %s.cli:vcf_stats_report" % PKG,
            "runtime_by_region_vis = %s.cli:runtime_by_region_vis" % PKG,
        ]
    },
)
