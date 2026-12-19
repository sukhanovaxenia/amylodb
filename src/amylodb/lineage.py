"""Private metadata kept out of the legacy dataclass and export."""

import hashlib, json, re
from pathlib import Path


def fingerprint(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def origin(r, digest, n, element=1, raw_id="", pdb="", text="", token=""):
    src = r.source_db
    a, b = r.region_start, r.region_end
    text = str(text or "")
    parts = []
    if src == "AmyloidAtlas" and a is None:
        for j, part in enumerate(text.split(","), 1):
            m = re.fullmatch(r"([A-Z])(\d+)-(\d+)", part.strip())
            if m:
                parts.append((j, m[1], part, int(m[2]), int(m[3])))
    elif a is not None and b is not None:
        tokens = text.split(",")
        part = (
            tokens[element - 1]
            if src == "AmyloidAtlas" and element <= len(tokens)
            else text
        )
        parts.append((element, "unspecified", part, a, b))
    parsed = [
        dict(
            source_segment_ordinal=j,
            chain_scope=ch,
            raw_token=part,
            source_start=l,
            source_end=u,
            is_inverted=l > u,
            legacy_coordinates_present=a is not None,
        )
        for j, ch, part, l, u in parts
    ]
    sid = (
        "S:"
        + hashlib.sha256(
            json.dumps(
                [src, r.record_id, (r.pdb_id or "").upper(), n, element, digest],
                ensure_ascii=False,
                separators=(",", ":"),
            ).encode()
        ).hexdigest()
    )
    r._origin = dict(
        segment_input_id=sid,
        source_name=src,
        source_file_sha256=digest,
        source_row_ordinal=n,
        source_element_ordinal=element,
        raw_record_id=str(raw_id if raw_id is not None else ""),
        parser_record_id=r.record_id,
        raw_pdb_id=str(pdb or ""),
        pdb_id=(r.pdb_id or "").upper() or "NO_PDB",
        raw_range_text=text,
        parsed_segments=parsed,
        parse_sequence_state="present" if r.sequence else "empty_after_parse",
        variant_token=token,
    )
