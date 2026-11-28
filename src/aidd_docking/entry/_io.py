"""Entry-owned plain file records; no chemistry, probes or subprocess imports."""
from __future__ import annotations

import hashlib
import json
import math
import os
from pathlib import Path, PosixPath, WindowsPath
import stat

MAX_FILE_BYTES = 16 * 1024 * 1024


class EntryError(ValueError):
    def __init__(self, code, message, *, stage="config", blocked=True, evidence=None):
        super().__init__(message)
        self.code, self.stage, self.blocked = code, stage, blocked
        self.evidence = evidence if evidence is not None else {}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encode(value):
    return (json.dumps(value, sort_keys=True, indent=2, allow_nan=False)+"\n").encode()


def loads(data):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError("Duplicate JSON field: "+key)
            result[key] = value
        return result
    def nonfinite(value):
        raise ValueError("Nonfinite JSON constant: "+value)
    return json.loads(data, object_pairs_hook=unique, parse_constant=nonfinite)


def evidence_snapshot(value, *, record_types=()):
    """Bounded diagnostic copy, never a validator or object serializer.

    Only exact builtin containers/scalars, concrete paths and explicitly listed
    local record classes are inspected. No repr, user to_dict, properties or
    iteration over opaque objects. Truncation is explicit, not silent evidence
    completeness. Limits apply across the whole snapshot, including dict keys.
    """
    from dataclasses import fields
    remaining = {"nodes":512, "characters":4096}
    notices, active = set(), set()

    def text(value):
        count = min(2048, remaining["characters"])
        remaining["characters"] -= min(len(value), count)
        if len(value)>count:
            notices.add("text_limit")
            return value[:count]+"[truncated]"
        return value

    def visit(item, depth=0):
        remaining["nodes"] -= 1
        if remaining["nodes"]<0 or depth>12:
            notices.add("node_or_depth_limit")
            return {"unavailable":"snapshot limit"}
        cls = type(item)
        if item is None or cls is bool:
            return item
        if cls is str:
            return text(item)
        if cls is int:
            if item.bit_length()<=256:
                return item
            notices.add("integer_limit")
            return {"unavailable":"oversized integer"}
        if cls is float:
            if math.isfinite(item):
                return item
            notices.add("nonfinite_number")
            return {"unavailable":"nonfinite number"}
        if cls in (PosixPath, WindowsPath):
            return text(str(item))
        if cls not in (dict, list, tuple) and cls not in record_types:
            notices.add("opaque_object")
            return {"unavailable":"opaque object"}
        identity = id(item)
        if identity in active:
            notices.add("cycle")
            return {"unavailable":"cyclic reference"}
        active.add(identity)
        try:
            if cls in (list, tuple):
                result = [visit(v, depth+1) for v in item[:64]]
                if len(item)>64:
                    notices.add("container_limit")
                    result.append({"unavailable":"remaining items truncated"})
                return result
            if cls is dict:
                # Preserve small locators/status/count claims before large QC
                # payloads, regardless of the original JSON/dict key ordering.
                priority = ("directory","root","relative_path","sha256","size_bytes",
                            "schema_id","status","delivery_status","pose_count",
                            "probe_spawn_attempts","docking_spawn_attempts","execution_reference")
                pairs = []
                for index, (key, v) in enumerate(item.items()):
                    if index>=64:
                        notices.add("container_limit")
                        break
                    if type(key) is str:
                        pairs.append((key,v))
                    else:
                        notices.add("nonstring_key")
                pairs.sort(key=lambda pair:priority.index(pair[0]) if pair[0] in priority else len(priority))
            else:
                pairs = ((f.name, object.__getattribute__(item,f.name)) for f in fields(cls))
            result = {}
            for index, (key, v) in enumerate(pairs):
                if index>=64 or remaining["nodes"]<=0:
                    notices.add("container_or_node_limit")
                    break
                if type(key) is not str:
                    notices.add("nonstring_key")
                    continue
                safe_key = text(key)
                if safe_key in result:
                    notices.add("truncated_key_collision")
                    continue
                result[safe_key] = visit(v, depth+1)
            return result
        finally:
            active.remove(identity)

    copied = visit(value)
    # Defense in depth for JSON escaping/formatting overhead. This preview is
    # still explicitly incomplete and never promoted into verified evidence.
    encoded = encode(copied)
    if len(encoded)>65536:
        notices.add("encoded_size_limit")
        copied = {"preview":encoded[:2048].decode("utf-8",errors="replace")}
    return {"value":copied, "complete":not notices, "notices":sorted(notices),
            "limits":{"bytes":65536,"nodes":512,"characters":4096,"depth":12,"items_per_container":64}}


def plain_path(value, base):
    if type(value) is not str or not value.strip() or "\\" in value or any(ord(c)<32 or ord(c)==127 for c in value):
        raise EntryError("ENTRY_PATH_INVALID", "Use a nonempty path without controls/backslashes")
    path = Path(value)
    if not path.is_absolute():
        path = Path(base) / path
    path = path.absolute()
    if any(p.is_symlink() for p in (path, *path.parents)):
        raise EntryError("ENTRY_PATH_INVALID", "Symlink paths and ancestors are refused")
    return path.resolve()


def read_file(path):
    path = plain_path(str(path), Path.cwd())
    fd = os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
    try:
        info = os.fstat(fd)
        if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1 or info.st_size > MAX_FILE_BYTES:
            raise EntryError("ENTRY_INPUT_INVALID", "Input must be one regular single-link file within16 MiB")
        data = bytearray()
        while len(data) <= MAX_FILE_BYTES:
            part = os.read(fd, min(65536, MAX_FILE_BYTES+1-len(data)))
            if not part:
                break
            data.extend(part)
        if not data or len(data) > MAX_FILE_BYTES:
            raise EntryError("ENTRY_INPUT_INVALID", "Input must be nonempty and within16 MiB")
        return bytes(data)
    finally:
        os.close(fd)


def binding(path, role, expected=None):
    data = read_file(path)
    if expected is not None and sha(data) != expected:
        raise EntryError("ENTRY_INPUT_CHANGED", "Input SHA256 differs: "+role)
    return {"role": role, "path": str(path), "sha256": sha(data), "size_bytes": len(data)}


def recheck_binding(item):
    data = read_file(item["path"])
    if sha(data)!=item["sha256"] or len(data)!=item["size_bytes"]:
        raise EntryError("ENTRY_INPUT_CHANGED", "Input size/path binding differs: "+item["role"])
    return data
