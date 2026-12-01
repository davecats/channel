"""Read and write dns-pipe field files (vfield*.dat), format of primcylsync.cpl (outstats / restart).

Layout: text header "name=value" lines, padded with newlines to byte 1024; float64 y(0..ny);
int32 iy0(0..nz); then for iy = 1..ny, ix = 0..nx, iz = -nz..nz with iy >= iy0(|iz|):
one VELOCITY = (u, v, w) complex128.  The iy = 0 row is not stored (the reader rebuilds it from
the axis closure for modes with iy0 = 0).

Fields are held as V[iy, ix, iz + nz, c] (c = 0, 1, 2 for u, v, w), complex128, ny + 1 rows,
zero where a mode is absent (iy < iy0(|iz|)) and on row 0.
"""
import re
import sys

import numpy as np

HEADER_BYTES = 1024


def read(path):
    with open(path, 'rb') as f:
        raw = f.read()
    text = raw[:HEADER_BYTES].decode('ascii')
    hdr = {}
    for k, v in re.findall(r'([A-Za-z_]\w*)=([^\t\n]*)', text):
        hdr[k] = v
    nx, ny, nz = int(hdr['nx']), int(hdr['ny']), int(hdr['nz'])
    pos = HEADER_BYTES
    y = np.frombuffer(raw, '<f8', ny + 1, pos); pos += 8 * (ny + 1)
    iy0 = np.frombuffer(raw, '<i4', nz + 1, pos).copy(); pos += 4 * (nz + 1)
    V = np.zeros((ny + 1, nx + 1, 2 * nz + 1, 3), complex)
    for iy in range(1, ny + 1):
        ms = [iz for iz in range(-nz, nz + 1) if iy >= iy0[abs(iz)]]
        n = (nx + 1) * len(ms) * 3
        rec = np.frombuffer(raw, '<c16', n, pos).reshape(nx + 1, len(ms), 3); pos += 16 * n
        V[iy, :, [iz + nz for iz in ms], :] = rec.transpose(1, 0, 2)
    if pos != len(raw):
        raise ValueError(f'{path}: {len(raw) - pos} trailing bytes')
    return dict(header_text=text, header=hdr, nx=nx, ny=ny, nz=nz, y=y.copy(), iy0=iy0, V=V)


def write(path, f):
    nx, ny, nz, iy0 = f['nx'], f['ny'], f['nz'], f['iy0']
    head = f['header_text'].encode('ascii')
    assert len(head) == HEADER_BYTES
    parts = [head, np.asarray(f['y'], '<f8').tobytes(), np.asarray(iy0, '<i4').tobytes()]
    for iy in range(1, ny + 1):
        ms = [iz + nz for iz in range(-nz, nz + 1) if iy >= iy0[abs(iz)]]
        parts.append(np.ascontiguousarray(f['V'][iy][:, ms, :], '<c16').tobytes())
    with open(path, 'wb') as out:
        out.write(b''.join(parts))


def make_header(nx, ny, nz, alpha0, htcoef, Re, flow_name, flow_value, u_conv, time):
    """Header text as dns-pipe writes it (WRITE BY NAME, CPL number formatting)."""
    g = lambda x: f'{x:.6g}'
    text = (f'nx={nx}\tny={ny}\tnz={nz}\nalpha0={g(alpha0)}\thtcoef={g(htcoef)}\tRe={g(Re)}\n'
            f'{flow_name}={g(flow_value)}\nu_conv={g(u_conv)}\ntime={g(time)}\n')
    return text + '\n' * (HEADER_BYTES - len(text))


if __name__ == '__main__':
    # Round trip: python3 -I vfield.py in.dat out.dat
    write(sys.argv[2], read(sys.argv[1]))


def read_dump(path, nx, ny, nz, iy0, ylo=0, rowshift=0):
    """Read a dump of dump.cpl: for iy = ylo..ny-rowshift, ix, iz with iy >= iy0(|iz|) + rowshift,
    one VELOCITY each.  dumpV: ylo = 0, rowshift = 0; dumpold: ylo = 1, rows iy0+1..ny-1 (rowshift = 1)."""
    raw = np.fromfile(path, '<c16')
    V = np.zeros((ny + 1, nx + 1, 2 * nz + 1, 3), complex)
    pos = 0
    for iy in range(ylo, ny + 1 - rowshift):
        ms = [iz for iz in range(-nz, nz + 1) if iy >= iy0[abs(iz)] + rowshift]
        n = (nx + 1) * len(ms) * 3
        V[iy, :, [iz + nz for iz in ms], :] = raw[pos:pos + n].reshape(nx + 1, len(ms), 3).transpose(1, 0, 2)
        pos += n
    if pos != raw.size:
        raise ValueError(f'{path}: {raw.size - pos} values left over')
    return V
