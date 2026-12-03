"""Minimal Arrow IPC (Feather v2) reader, Python 3 standard library only.

Supports what the Male CNS v1.0 flat-connectome feather files use:
Int, FloatingPoint, Bool, Utf8/LargeUtf8, List (of primitives), dictionary-
encoded columns, and uncompressed or LZ4_FRAME-compressed buffers.
ZSTD-compressed buffers are not supported (raises).

read_feather(path, columns=None) -> (nrows, {name: list_of_values})
"""
import struct

# ---------------------------------------------------------------- flatbuffers


class Table:
    def __init__(self, buf, pos):
        self.b = buf
        self.pos = pos
        vt = pos - struct.unpack_from("<i", buf, pos)[0]
        self.vt = vt
        self.vtlen = struct.unpack_from("<H", buf, vt)[0]

    def _off(self, field):
        o = 4 + 2 * field
        if o >= self.vtlen:
            return 0
        return struct.unpack_from("<H", self.b, self.vt + o)[0]

    def scalar(self, field, fmt, default=0):
        o = self._off(field)
        if not o:
            return default
        return struct.unpack_from("<" + fmt, self.b, self.pos + o)[0]

    def _ind(self, field):
        o = self._off(field)
        if not o:
            return None
        p = self.pos + o
        return p + struct.unpack_from("<I", self.b, p)[0]

    def table(self, field):
        p = self._ind(field)
        return None if p is None else Table(self.b, p)

    def string(self, field):
        p = self._ind(field)
        if p is None:
            return None
        n = struct.unpack_from("<I", self.b, p)[0]
        return self.b[p + 4:p + 4 + n].decode("utf-8")

    def vec_tables(self, field):
        p = self._ind(field)
        if p is None:
            return []
        n = struct.unpack_from("<I", self.b, p)[0]
        out = []
        for i in range(n):
            q = p + 4 + 4 * i
            out.append(Table(self.b, q + struct.unpack_from("<I", self.b, q)[0]))
        return out

    def vec_structs(self, field, fmt):
        p = self._ind(field)
        if p is None:
            return []
        n = struct.unpack_from("<I", self.b, p)[0]
        size = struct.calcsize("<" + fmt)
        return [struct.unpack_from("<" + fmt, self.b, p + 4 + size * i) for i in range(n)]


def root(buf):
    return Table(buf, struct.unpack_from("<I", buf, 0)[0])

# ---------------------------------------------------------------- LZ4 frame


def lz4_block(src, out):
    i, n = 0, len(src)
    while i < n:
        tok = src[i]
        i += 1
        ll = tok >> 4
        if ll == 15:
            while True:
                x = src[i]
                i += 1
                ll += x
                if x != 255:
                    break
        out += src[i:i + ll]
        i += ll
        if i >= n:
            break
        off = src[i] | (src[i + 1] << 8)
        i += 2
        ml = tok & 15
        if ml == 15:
            while True:
                x = src[i]
                i += 1
                ml += x
                if x != 255:
                    break
        ml += 4
        start = len(out) - off
        if off >= ml:
            out += out[start:start + ml]
        else:
            for k in range(ml):
                out.append(out[start + k])


def lz4_frame(data):
    if struct.unpack_from("<I", data, 0)[0] != 0x184D2204:
        raise ValueError("not an LZ4 frame")
    flg = data[4]
    i = 6
    if flg & 0x08:
        i += 8
    if flg & 0x01:
        i += 4
    i += 1  # header checksum
    out = bytearray()
    while True:
        bs = struct.unpack_from("<I", data, i)[0]
        i += 4
        if bs == 0:
            break
        raw = bs & 0x80000000
        bs &= 0x7FFFFFFF
        blk = data[i:i + bs]
        i += bs
        if raw:
            out += blk
        else:
            lz4_block(blk, out)
        if flg & 0x10:
            i += 4
    return bytes(out)

# ---------------------------------------------------------------- Arrow IPC


def _schema_fields(schema):
    fields = []
    for f in schema.vec_tables(1):
        fields.append(_field(f))
    return fields


def _field(f):
    d = f.table(4)
    return {
        "name": f.string(0),
        "type_type": f.scalar(2, "B"),
        "type": f.table(3),
        "dict_id": d.scalar(0, "q") if d is not None else None,
        "index_type": d.table(1) if d is not None else None,
        "children": [_field(c) for c in f.vec_tables(5)],
    }


class _Batch:
    def __init__(self, buf, body_off, rb):
        self.nodes = rb.vec_structs(1, "qq")
        self.bufs = rb.vec_structs(2, "qq")
        comp = rb.table(3)
        self.codec = None if comp is None else comp.scalar(0, "b")
        self.buf = buf
        self.body = body_off
        self.length = rb.scalar(0, "q")
        self.ni = 0
        self.bi = 0

    def next_node(self):
        n = self.nodes[self.ni]
        self.ni += 1
        return n

    def next_buf(self):
        off, ln = self.bufs[self.bi]
        self.bi += 1
        raw = self.buf[self.body + off:self.body + off + ln]
        if self.codec is None or ln == 0:
            return raw
        ulen = struct.unpack_from("<q", raw, 0)[0]
        if ulen == -1:
            return raw[8:]
        if self.codec != 0:
            raise NotImplementedError("ZSTD buffers are not supported")
        return lz4_frame(raw[8:])


INT_FMT = {(8, True): "b", (8, False): "B", (16, True): "h", (16, False): "H",
           (32, True): "i", (32, False): "I", (64, True): "q", (64, False): "Q"}


def _valid(vbuf, n, nulls):
    if nulls == 0 or not vbuf:
        return None
    return [(vbuf[i >> 3] >> (i & 7)) & 1 for i in range(n)]


def _prim(fmt, data, n):
    return list(struct.unpack_from("<%d%s" % (n, fmt), data, 0)) if n else []


def _decode(field, batch, dicts, keep):
    n, nulls = batch.next_node()
    tt = field["type_type"]
    vb = batch.next_buf()
    valid = _valid(vb, n, nulls)
    vals = None
    if field["dict_id"] is not None:
        it = field["index_type"]
        fmt = INT_FMT[(it.scalar(0, "i"), bool(it.scalar(1, "B")))] if it else "i"
        idx = _prim(fmt, batch.next_buf(), n)
        if keep:
            d = dicts[field["dict_id"]]
            vals = [d[k] for k in idx]
    elif tt == 2:  # Int
        t = field["type"]
        fmt = INT_FMT[(t.scalar(0, "i"), bool(t.scalar(1, "B")))]
        data = batch.next_buf()
        if keep:
            vals = _prim(fmt, data, n)
    elif tt == 3:  # FloatingPoint
        prec = field["type"].scalar(0, "h")
        data = batch.next_buf()
        if keep:
            vals = _prim({1: "f", 2: "d"}[prec], data, n)
    elif tt == 6:  # Bool
        data = batch.next_buf()
        if keep:
            vals = [bool((data[i >> 3] >> (i & 7)) & 1) for i in range(n)]
    elif tt in (5, 20, 4, 19):  # Utf8, LargeUtf8, Binary, LargeBinary
        ofmt = "q" if tt in (19, 20) else "i"
        offs = batch.next_buf()
        data = batch.next_buf()
        if keep:
            o = _prim(ofmt, offs, n + 1)
            if tt in (5, 20):
                vals = [data[o[i]:o[i + 1]].decode("utf-8") for i in range(n)]
            else:
                vals = [bytes(data[o[i]:o[i + 1]]) for i in range(n)]
    elif tt in (12, 21):  # List, LargeList
        ofmt = "q" if tt == 21 else "i"
        offs = batch.next_buf()
        child = _decode(field["children"][0], batch, dicts, keep)
        if keep:
            o = _prim(ofmt, offs, n + 1)
            vals = [child[o[i]:o[i + 1]] for i in range(n)]
    elif tt == 1:  # Null
        vals = [None] * n
    else:
        raise NotImplementedError("Arrow type id %d (%s)" % (tt, field["name"]))
    if keep and valid is not None:
        vals = [v if ok else None for v, ok in zip(vals, valid)]
    return vals


def read_feather(path, columns=None):
    with open(path, "rb") as fh:
        buf = fh.read()
    if buf[:6] != b"ARROW1" or buf[-6:] != b"ARROW1":
        raise ValueError("not an Arrow IPC file")
    flen = struct.unpack_from("<i", buf, len(buf) - 10)[0]
    footer = root(buf[len(buf) - 10 - flen:len(buf) - 10])
    fields = _schema_fields(footer.table(1))
    dict_blocks = footer.vec_structs(2, "qi4xq")
    rb_blocks = footer.vec_structs(3, "qi4xq")

    def message(block):
        off, mlen, blen = block
        p = off
        if struct.unpack_from("<I", buf, p)[0] == 0xFFFFFFFF:
            p += 4
        size = struct.unpack_from("<i", buf, p)[0]
        msg = root(buf[p + 4:p + 4 + size])
        return msg, off + mlen

    # dictionary value fields by id
    dfields = {}

    def collect(fs):
        for f in fs:
            if f["dict_id"] is not None:
                vf = dict(f)
                vf["dict_id"] = None
                dfields[f["dict_id"]] = vf
            collect(f["children"])
    collect(fields)

    dicts = {}
    for blk in dict_blocks:
        msg, body = message(blk)
        db = msg.table(2)
        did = db.scalar(0, "q")
        b = _Batch(buf, body, db.table(1))
        vals = _decode(dfields[did], b, dicts, True)
        if db.scalar(2, "B"):
            dicts[did] = dicts.get(did, []) + vals
        else:
            dicts[did] = vals

    want = None if columns is None else set(columns)
    out = {f["name"]: [] for f in fields if want is None or f["name"] in want}
    nrows = 0
    for blk in rb_blocks:
        msg, body = message(blk)
        b = _Batch(buf, body, msg.table(2))
        nrows += b.length
        for f in fields:
            keep = want is None or f["name"] in want
            v = _decode(f, b, dicts, keep)
            if keep:
                out[f["name"]].extend(v)
    return nrows, out
