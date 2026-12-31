"""Build precompiled platform binary wheels bundling the C++20/OpenMP LITTORAL engine."""
from __future__ import annotations

import os
import sys
from pathlib import Path
from setuptools import Distribution, setup
from setuptools.command.build_py import build_py as _build_py

try:
    from setuptools.command.bdist_wheel import bdist_wheel as _bdist_wheel
except ImportError:  # pragma: no cover
    from wheel.bdist_wheel import bdist_wheel as _bdist_wheel  # type: ignore[no-redef]

ROOT = Path(__file__).resolve().parent


class BuildLittoralNative(_build_py):
    """Compile the native C++20/OpenMP + vendored zlib-ng binary into littoral/_littoral."""

    def run(self) -> None:
        super().run()
        if os.environ.get("LITTORAL_SKIP_NATIVE_BUILD") == "1":
            return
        sys.path.insert(0, str(ROOT / "src"))
        from littoral._backend import _source_digest, build_native

        out_bin = Path(self.build_lib) / "littoral" / "_littoral"
        out_bin.parent.mkdir(parents=True, exist_ok=True)
        build_native(force=True, output_path=out_bin)
        os.chmod(out_bin, 0o755)
        out_bin.with_suffix(".digest").write_text(_source_digest() + "\n", encoding="ascii")


class PlatformWheel(_bdist_wheel):
    def finalize_options(self) -> None:
        super().finalize_options()
        self.root_is_pure = False

    def get_tag(self) -> tuple[str, str, str]:
        _py, _abi, plat = super().get_tag()
        return ("py3", "none", plat)


class BinaryDistribution(Distribution):
    def has_ext_modules(self) -> bool:
        return True


setup(
    distclass=BinaryDistribution,
    cmdclass={"build_py": BuildLittoralNative, "bdist_wheel": PlatformWheel},
)
