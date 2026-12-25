#!/usr/bin/env python3
"""Rebuild assets/refdb.tar.gz and assets/pfdb.tar.gz from the unpacked
refdb/ and pfdb/ directories.

CONTRIBUTING.md tells contributors to rebuild and commit the packed copies
after a database change, but until now no script in the repo did the packing,
so the instruction was unfollowable. This script packs deterministically:
members are added in sorted order with zeroed timestamps and fixed metadata,
so the same directory contents always yield byte-identical archives and a
code review sees real changes instead of tar noise.

Member paths carry the top-level directory name (refdb/...), which the boot
unpacker accepts: it tolerates a wrapper directory and locates the payload
either way.
"""
import argparse, gzip, io, os, sys, tarfile


def pack_dir(src, dest):
    """Pack the files under src deterministically into a gzipped tar at dest."""
    # flaw 578: a src or dest that is not a path-like (None, a number from a
    # scripted caller) crashed os.path.abspath with a raw TypeError instead of
    # the honest SystemExit every other bad-input path in this tool gives
    if not isinstance(src, (str, bytes, os.PathLike)):
        raise SystemExit(f"source directory missing or empty: {src!r}")
    if not isinstance(dest, (str, bytes, os.PathLike)):
        raise SystemExit(f"destination is not a usable path: {dest!r}")
    src = os.path.abspath(src)
    if not os.path.isdir(src) or not os.listdir(src):
        raise SystemExit(f"source directory missing or empty: {src}")
    prefix = os.path.basename(src.rstrip(os.sep))
    # dotfiles (.DS_Store, ._* AppleDouble droppings) are OS junk, not database
    # content: a contributor packing on macOS would otherwise ship them into the
    # bundled archive forever
    # hidden DIRECTORIES are pruned too: os.walk only saw the files here, so
    # a .git/, .ipynb_checkpoints/ or __pycache__/ directory inside the source
    # tree shipped every file it held (their names carry no leading dot) into
    # the "database" archive -- megabytes of repo history or bytecode that the
    # unpacker then loads as reference data
    members = sorted(
        os.path.join(prefix, os.path.relpath(os.path.join(root, name), src))
        for root, dirs, files in os.walk(src)
        if not any(part not in (".", "..") and
                   (part.startswith(".") or part == "__pycache__")
                   for part in os.path.relpath(root, src).split(os.sep))
        for name in files
        if not name.startswith("."))
    # the packed archive must not live inside the source tree: the next run
    # would walk the previous archive as a member and the file would grow
    # every rebuild
    dest_dir = os.path.dirname(os.path.abspath(dest))
    if os.path.commonpath([src, dest_dir]) == src:
        raise SystemExit(
            f"destination {dest} is inside the source tree {src}; the archive "
            "would be re-packed into itself on the next run. Pack into a "
            "directory outside it (default: assets/).")
    os.makedirs(dest_dir, exist_ok=True)
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tar:
        for member in members:
            ti = tarfile.TarInfo(member.replace(os.sep, "/"))
            real = os.path.join(src, os.path.relpath(member, prefix))
            # flaw 567-B: only a regular file belongs in a database archive.
            # A symlink was followed on read, packing its target's bytes (from
            # anywhere on disk) under a member name that looks like database
            # content; a dangling symlink crashed with a raw FileNotFoundError
            # traceback; and a fifo/socket opened for reading BLOCKED the pack
            # forever. Refuse all three with an honest message instead.
            if os.path.islink(real):
                raise SystemExit(
                    f"{real} is a symlink; copy the real file into {src} "
                    "instead of linking it (packing would follow the link and "
                    "ship its target's bytes as database content)")
            if not os.path.isfile(real):
                raise SystemExit(
                    f"{real} is not a regular file (a dangling symlink, a fifo "
                    f"or a device node); remove it from {src} and repack")
            data = open(real, "rb").read()
            ti.size = len(data)
            ti.mode = 0o644
            ti.mtime = 0
            ti.type = tarfile.REGTYPE
            ti.uid = ti.gid = 0
            ti.uname = ti.gname = ""
            tar.addfile(ti, io.BytesIO(data))
    with open(dest, "wb") as fh:
        fh.write(gzip.compress(buf.getvalue(), mtime=0))
    print(f"packed {len(members)} file(s) -> {dest}")


def main():
    ap = argparse.ArgumentParser(description="Rebuild the bundled database archives.")
    ap.add_argument("--refdb", default="refdb", help="unpacked ResFinder directory")
    ap.add_argument("--pfdb", default="pfdb", help="unpacked PointFinder directory")
    ap.add_argument("--dest", default="assets", help="output directory for the archives")
    args = ap.parse_args()
    pack_dir(args.refdb, os.path.join(args.dest, "refdb.tar.gz"))
    pack_dir(args.pfdb, os.path.join(args.dest, "pfdb.tar.gz"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
