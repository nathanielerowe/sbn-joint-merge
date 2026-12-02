"""knobvals.py -- the stored knob values of every weight set in a CAF's globalTree.

CAFMaker writes globalTree as one caf::SRGlobal object, split. wgts[i].map (a
std::vector<caf::SRWeightMapEntry> inside the split std::vector<SRWeightPSet>) is therefore streamed
MEMBERWISE, which uproot cannot interpret ("memberwise serialization of AsArray"). This decodes
that one branch from its raw basket bytes. uproot is still used for everything else, and if a
future CAF stores the branch in a form uproot can read, uproot's own reading is used instead.

    import uproot
    from makedf.knobvals import knob_values
    kv = knob_values(uproot.open(caf))
    kv["GENIEReWeight_SBN_v1_multisigma_CoulombCCQE"]   # -> [("CoulombCCQE", [-1., 1., -2., 2., -3., 3.])]

Layout decoded (one entry; ROOT's memberwise collection streaming, all integers big-endian):
    uint32 bytecount|0x40000000, uint16 version|0x4000 (memberwise flag)
    uint16 element class version [, uint32 checksum if that version is 0]
    per weight set:  int32 n
                     n x SRWeightParam   (each: bytecount, version[, checksum], name, mean, width, covidx)
                     if n > 0: bytecount, version, then n x (int32 size, size x float32)   [all vals]
Every object carries its own byte count; the decoder checks each one and raises
KnobValueError on any mismatch rather than returning something it is unsure of.
"""
import struct

import numpy as np

kByteCountMask = 0x40000000
kStreamedMemberWise = 0x4000


class KnobValueError(RuntimeError):
    pass


class _Cursor:
    def __init__(self, data):
        self.d, self.p = data, 0

    def take(self, n):
        if self.p + n > len(self.d):
            raise KnobValueError(f"wgts.map: ran past the end of the data at byte {self.p} (+{n})")
        b = self.d[self.p:self.p + n]
        self.p += n
        return b

    def u8(self):
        return self.take(1)[0]

    def u16(self):
        return struct.unpack(">H", self.take(2))[0]

    def i32(self):
        return struct.unpack(">i", self.take(4))[0]

    def u32(self):
        return struct.unpack(">I", self.take(4))[0]

    def f32(self):
        return struct.unpack(">f", self.take(4))[0]

    def bytecount(self):
        """Read a ROOT byte count; return the position the object must end at."""
        bc = self.u32()
        if not bc & kByteCountMask:
            raise KnobValueError(f"wgts.map: expected a byte count at byte {self.p - 4}, found 0x{bc:08x}")
        return self.p + (bc & ~kByteCountMask)

    def version_checksum(self):
        v = self.u16()
        if v == 0:                                   # unversioned (foreign) class: a checksum follows
            self.u32()
        return v

    def std_string(self):
        # inside these objects a std::string comes with its own byte count and version
        end = None
        if self.p + 4 <= len(self.d) and self.d[self.p] & 0x40:
            end = self.bytecount()
            self.u16()
        n = self.u8()
        if n == 255:
            n = self.i32()
        s = bytes(self.take(n)).decode("utf-8", "replace")
        if end is not None and self.p != end:
            raise KnobValueError(f"wgts.map: string ends at byte {self.p}, its byte count says {end}")
        return s

    def expect_end(self, end, what):
        if self.p != end:
            raise KnobValueError(f"wgts.map: {what} ends at byte {self.p}, its byte count says {end}")


def _decode_memberwise(data, n_psets):
    c = _Cursor(bytes(data))
    end_all = c.bytecount()
    version = c.u16()
    if not version & kStreamedMemberWise:
        raise KnobValueError(f"wgts.map: not memberwise (version 0x{version:04x})")
    c.version_checksum()                             # element class (SRWeightMapEntry) version
    out = []
    for _ in range(n_psets):
        n = c.i32()
        if n < 0 or n > 100000:
            raise KnobValueError(f"wgts.map: implausible number of parameters {n} at byte {c.p - 4}")
        names = []
        for _ in range(n):                           # member 1: param (SRWeightParam), for all n entries
            end = c.bytecount()
            c.version_checksum()
            names.append(c.std_string())
            c.f32(), c.f32(), c.i32()                # mean, width, covidx
            c.expect_end(end, "SRWeightParam")
        vals = []
        if n:                                        # member 2: vals of all n entries, ONE object
            end = c.bytecount()
            c.u16()
            for _ in range(n):
                m = c.i32()
                if m < 0 or 4 * m > len(c.d) - c.p:
                    raise KnobValueError(f"wgts.map: implausible vector size {m} at byte {c.p - 4}")
                vals.append(np.frombuffer(c.take(4 * m), dtype=">f4").astype(float).tolist())
            c.expect_end(end, "vals")
        out.append(list(zip(names, vals)))
    c.expect_end(end_all, "wgts.map")
    if c.p != len(c.d):
        raise KnobValueError(f"wgts.map: {len(c.d) - c.p} unread bytes after the last weight set")
    return out


def _branch(tree, suffix):
    hits = [k for k in tree.keys() if k.split("/")[-1] == suffix]
    return tree[hits[0]] if hits else None


def knob_values(f):
    """{weight set name: [(parameter name, [knob value per universe])]} from an open uproot file.
    Raises KnobValueError if globalTree or the values cannot be read."""
    try:
        g = f["globalTree"]
    except Exception as e:
        raise KnobValueError(f"no globalTree: {e}")
    nb = _branch(g, "wgts.name")
    if nb is None:
        raise KnobValueError("globalTree has no wgts.name branch")
    names = [str(x) for x in nb.array(library="np", entry_stop=1)[0]]
    mb = _branch(g, "wgts.map")
    if mb is None:
        raise KnobValueError("globalTree has no wgts.map branch")
    try:                                             # a layout uproot understands (e.g. not memberwise)
        first = mb.array(library="ak", entry_stop=1)[0]
        maps = [[(str(e["param"]["name"]), [float(x) for x in e["vals"]]) for e in ps] for ps in first]
    except Exception:
        if mb.num_baskets < 1:
            raise KnobValueError("wgts.map has no baskets")
        bk = mb.basket(0)
        off = bk.byte_offsets
        data = bk.data if off is None else bk.data[off[0]:off[1]]
        maps = _decode_memberwise(data, len(names))
    if len(maps) != len(names):
        raise KnobValueError(f"wgts.map has {len(maps)} weight sets, wgts.name {len(names)}")
    return dict(zip(names, maps))


def _main(argv):
    """python3 -m makedf.knobvals <caf.root> [name filter]: print what caf_knobs.C prints."""
    import uproot
    if not argv:
        print("usage: python3 -m makedf.knobvals <caf.root> [name filter]")
        return 1
    flt = argv[1] if len(argv) > 1 else ""
    kv = knob_values(uproot.open(argv[0]))
    g = uproot.open(argv[0])["globalTree"]
    types = dict(zip(kv, g[[k for k in g.keys() if k.endswith("wgts.type")][0]].array(library="np", entry_stop=1)[0]))
    plus = [1., -1., 2., -2., 3., -3.]
    n = {"plus-first": 0, "minus-first": 0, "other": 0}
    print(f"{argv[0]}: {len(kv)} weight sets")
    for name, params in kv.items():
        if flt and flt not in name:
            continue
        print(f"\n{name}  (type {int(types[name])}, {len(params)} parameter(s))")
        for p, vals in params:
            shown = ", ".join(f"{v:g}" for v in vals[:12]) + (f", ... ({len(vals)} values)" if len(vals) > 12 else "")
            tag = ""
            if int(types[name]) == 3 and len(vals) > 1:
                head = vals[:6]
                tag = ("plus-first" if head == plus[:len(head)] else
                       "minus-first" if head == [-x for x in plus[:len(head)]] else "other")
                n[tag] += 1
                tag = "  -> " + tag
            print(f"    {p:28s} vals [{shown}]{tag}")
    print(f"\n+/- sigma parameters: plus-first {n['plus-first']}, minus-first {n['minus-first']}, other {n['other']}")
    return 0


if __name__ == "__main__":
    import sys
    sys.exit(_main(sys.argv[1:]))
