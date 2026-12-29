"""Collects packets that volunteer SatNOGS ground stations received from the app's satellites.

    python tools/packets.py packets.json

Run it again with the same file and it carries on: the satellites checked longest ago come first.
SatNOGS allows about 50 questions an hour, so each run asks at most 40 and stops if told to wait.
Much of what stations file is noise that looked like a signal, so only packets that pass a test are kept.
Data: SatNOGS Network, CC BY-SA 4.0. Uses only Python's standard library.
"""
import json
import re
import sys
import time
import urllib.error
import urllib.request
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

API = "https://network.satnogs.org/api/observations/?format=json&status=good&norad_cat_id="
FILES = "https://s3.eu-central-1.wasabisys.com/satnogs-network/"  # the only place packets are read from
# Cars and houses send the same kind of message on these, so a station usually hears its neighbours, not space
GROUND = (144_390_000, 144_575_000, 144_640_000, 144_660_000, 144_800_000, 144_930_000, 145_175_000, 145_570_000)
WHOLE = 0.4  # show a picture only if at least this much of it came through
PER_RUN, PASSES, FRAMES, KEEP = 40, 8, 12, 6


class Wait(Exception):
    """SatNOGS asked us to slow down."""


def download(url, limit=5_000_000):
    request = urllib.request.Request(url, headers={"User-Agent": "satellite-packet-collector/1.0"})
    try:
        with urllib.request.urlopen(request, timeout=25) as r:
            return r.read(limit)
    except urllib.error.HTTPError as e:
        if e.code == 429:
            raise Wait from e
        raise


def ax25(b):
    """Amateur radio packet: returns (from, to, relays, body), or None if the addresses aren't valid."""
    calls, i = [], 0
    while len(calls) < 10:
        a = b[i:i + 7]
        if len(a) < 7 or any(c & 1 for c in a[:6]):
            return None
        name = "".join(chr(c >> 1) for c in a[:6])
        if not re.fullmatch(r"[A-Z0-9]{1,6} *", name):
            return None
        ssid = a[6] >> 1 & 15
        calls.append(name.strip() + (f"-{ssid}" if ssid else ""))
        i += 7
        if a[6] & 1:
            break
    else:
        return None
    if len(calls) < 2 or len(b) <= i:
        return None
    body = b[i + 2:] if b[i] & 0xEF == 0x03 else b[i + 1:]
    return calls[1], calls[0], calls[2:], body


def readable(b):
    return "".join(chr(c) if 32 <= c < 127 else "\n" if c in (10, 13) else "\u00b7" for c in b).strip("\n\u00b7 ")


def mostly_text(b):
    return len(b) >= 4 and sum(32 <= c < 127 or c in (9, 10, 13) for c in b) >= 0.85 * len(b)


def morse(text):
    """Static decodes as strings of short letters (E, I, S, T...). Real Morse has words with other letters too."""
    words = text.split()
    return any(len(w) >= 5 and len(set(w) - set("EISH5TMO0AN+/=?-")) >= 3 for w in words) or any(w in words for w in ("HELLO", "TOKYO", "CAMSAT"))


def steady(frames):
    """Frames from one pass that share a length and many fixed bytes. Noise never repeats itself like that."""
    groups, good = defaultdict(list), set()
    for n, b in enumerate(frames):
        if len(b) >= 16:
            groups[len(b)].append(n)
    for size, group in groups.items():
        if len(group) < 3:
            continue
        same = [frames[group[0]][i] for i in range(size) if len({frames[n][i] for n in group}) == 1]
        if len(same) >= max(6, size * 0.15) and len(set(same)) >= 4:
            good.update(group)
    return good


def understand(frames):
    """One entry per frame: a dictionary if it's believable, None if it could be noise."""
    good, out = steady(frames), []
    for n, b in enumerate(frames):
        packet = ax25(b)
        if filler(b):
            p = None
        elif packet:
            sender, to, relays, body = packet
            p = {"kind": "message" if mostly_text(body) else "data", "from": sender, "to": to}
            if relays:
                p["via"] = relays
            if mostly_text(body):
                p["text"] = readable(body)[:240]
        elif len(b) >= 8 and all(32 <= c < 127 or c in (10, 13) for c in b):
            text = " ".join(b.decode("ascii").split())
            p = {"kind": "morse", "text": text[:240]} if morse(text) else None
        elif n in good:
            words = [w.decode().strip() for w in re.findall(rb"[A-Za-z][A-Za-z0-9 .,!?'_:-]{7,}", b)]
            words = max((w for w in words if not same_letter(w)), key=len, default="")
            p = {"kind": "data", **({"text": words} if words else {})}
        else:
            p = None
        if p:
            p.update(size=len(b), hex=b[:64].hex())
        out.append(p)
    return out


def rows_of(png):
    """Brightness values of an ordinary 8-bit PNG, row by row, or None."""
    if png[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    w, h, depth, color, _, _, laced = (int.from_bytes(png[a:b], "big") for a, b in ((16, 20), (20, 24), (24, 25), (25, 26), (26, 27), (27, 28), (28, 29)))
    step = {0: 1, 2: 3, 6: 4}.get(color)
    if depth != 8 or laced or not step or not 0 < w * h <= 4_000_000:
        return None
    data, i = b"", 8
    while i + 12 <= len(png):
        size = int.from_bytes(png[i:i + 4], "big")
        data += png[i + 8:i + 8 + size] if png[i + 4:i + 8] == b"IDAT" else b""
        i += size + 12
    try:
        raw = zlib.decompressobj().decompress(data, (w * step + 1) * h)
    except zlib.error:
        return None
    line, before, rows = w * step, bytearray(w * step), []
    for y in range(len(raw) // (line + 1)):
        kind, r = raw[y * (line + 1)], bytearray(raw[y * (line + 1) + 1:(y + 1) * (line + 1)])
        for x in range(line if kind else 0):
            a, b, c = (r[x - step], before[x], before[x - step]) if x >= step else (0, before[x], 0)
            if kind == 4:
                p = a + b - c
                a = min((abs(p - a), 0, a), (abs(p - b), 1, b), (abs(p - c), 2, c))[2]
            r[x] = r[x] + (a if kind in (1, 4) else b if kind == 2 else (a + b) // 2) & 255
        before = r
        rows.append(r[(1 if step > 1 else 0)::step])
    return rows


def filler(b):
    """Transmitters send 0101... between messages to keep receivers in step. It reads as UUUU."""
    return len(b) >= 8 and sum(c in (0x55, 0xAA) for c in b) > 0.8 * len(b)


def same_letter(text):
    """Empty parts of a packet can read as one letter over and over. Real words never do."""
    return len(text) >= 8 and max(text.count(c) for c in set(text)) > 0.6 * len(text)


def whole(png):
    """How much of a picture came through, from 0 to 1. Missing strips are one flat color or static.
    In a real picture, spots next to each other are alike. In static, they're no more alike than distant ones."""
    rows = rows_of(png)
    if not rows or len(rows) < 100:
        return 0
    w, smooth, blocks = len(rows[0]), 0, 0
    for top in range(0, len(rows) - 17, 16):
        near = far = 0
        for y in range(top, top + 14):
            a, b = rows[y], rows[y + 2]
            for x in range(0, w, 5):
                near += abs(a[x] - b[x])
                far += abs(a[x] - b[(x + w // 2) % w])
        blocks += 1
        smooth += far > 14 * (w / 5) * 4 and near < 0.6 * far
    return round(smooth / blocks, 2)


def moment(url):
    m = re.search(r"_(\d{4}-\d\d-\d\d)T(\d\d)-(\d\d)-(\d\d)", url)
    return "{}T{}:{}:{}Z".format(*m.groups()) if m else None


def on_ground(o):
    hz = o.get("observation_frequency") or o.get("transmitter_downlink_low") or 0
    return any(abs(hz - g) < 5000 for g in GROUND)


def newest(observations, fetch=download):
    """The latest pass with believable packets, how many passes were looked at, and whether files were missing."""
    passes = [o for o in observations if o.get("demoddata") and not on_ground(o)][:PASSES]
    for o in passes:
        urls = [d["payload_demod"] for d in o["demoddata"] if str(d.get("payload_demod")).startswith(FILES)
                and not re.search("MCIR|MSA", d["payload_demod"])][:FRAMES]  # these pictures are colored in from a stored map
        with ThreadPoolExecutor(6) as pool:
            frames = list(pool.map(fetch, urls))
        packets, seen = [], set()
        for u, b, p in zip(urls, frames, understand([b"" if u.endswith(".png") else b for u, b in zip(urls, frames)])):
            if u.endswith(".png"):
                score = whole(b)
                p = {"kind": "picture", "url": u, "whole": score} if score >= WHOLE else None
            if p and (key := b or u) not in seen:
                seen.add(key)
                packets.append({"at": moment(u) or o["start"], **p})
        packets.sort(key=lambda p: (-p.get("whole", 0), "text" not in p))  # best pictures first, then readable ones
        views = set()  # stations save the same view in many colors, so keep the best one from each moment
        packets = [p for p in packets if p["kind"] != "picture" or not (p["at"] in views or views.add(p["at"]))]
        if packets:
            return {"id": o["id"], "station": str(o.get("station_name") or "A volunteer station")[:80],
                    "hz": o.get("observation_frequency") or o.get("transmitter_downlink_low"),
                    "packets": packets[:KEEP]}, len(passes)
    return None, len(passes)


def still_good(entry):
    """False for results saved before pictures were scored and repeated letters were hidden, so they get checked again."""
    return not any(p["kind"] == "picture" and "whole" not in p or same_letter(p.get("text", ""))
                   for p in entry.get("latest", {}).get("packets", []))


def main(path):
    file = Path(path)
    saved = json.loads(file.read_text(encoding="utf-8"))["sats"] if file.exists() else {}
    radio = (Path(__file__).resolve().parent.parent / "radio.js").read_text(encoding="utf-8")
    ids = re.findall(r'"(\d+)":\[\[', radio)
    saved = {i: saved[i] for i in ids if i in saved and still_good(saved[i])}
    checked = failed = 0
    for i in sorted(ids, key=lambda i: saved.get(i, {}).get("checked", 0))[:PER_RUN]:
        try:
            latest, looked = newest(json.loads(download(API + i)))
        except Wait:
            print("SatNOGS asked us to wait, so this run stops here.")
            break
        except (OSError, ValueError, KeyError) as e:
            failed += 1
            print(f"{i}: {type(e).__name__}, kept what we had")
            continue
        entry = {"checked": int(time.time()), "looked": looked}
        latest = latest or saved.get(i, {}).get("latest")
        if latest:
            entry["latest"] = latest
        saved[i] = entry
        checked += 1
        time.sleep(1)
    if checked:
        file.write_text(json.dumps({"updated": int(time.time()), "sats": saved}, ensure_ascii=True, separators=(",", ":")), encoding="utf-8")
    print(f"Checked {checked}, failed {failed}. {sum('latest' in s for s in saved.values())} of {len(ids)} satellites have packets.")
    return 1 if failed and not checked else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "packets.json"))
