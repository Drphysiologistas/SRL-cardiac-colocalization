"""Seekable read-only file over HTTP Range requests (requests, proxy-aware)."""
import io, requests

class RangeFile(io.RawIOBase):
    def __init__(self, url, block=512 * 1024):
        self.url, self.block = url, block
        self.s = requests.Session(); self.s.headers["User-Agent"] = "srl-protocol/1.0"
        h = self.s.head(url, timeout=60); h.raise_for_status()
        self.size = int(h.headers["content-length"])
        self.pos = 0; self.cache = {}; self.bytes_fetched = 0; self.requests = 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, offset, whence=io.SEEK_SET):
        self.pos = offset if whence == io.SEEK_SET else (
            self.pos + offset if whence == io.SEEK_CUR else self.size + offset)
        return self.pos
    def _block(self, i):
        if i not in self.cache:
            start = i * self.block; end = min(self.size, start + self.block) - 1
            for attempt in range(5):
                try:
                    r = self.s.get(self.url, headers={"Range": f"bytes={start}-{end}"}, timeout=60)
                    r.raise_for_status(); assert r.status_code == 206, r.status_code
                    break
                except Exception:
                    if attempt == 4: raise
                    import time; time.sleep(3 * (attempt + 1))
            self.cache[i] = r.content; self.bytes_fetched += len(r.content); self.requests += 1
            if len(self.cache) > 96:  # keep memory bounded
                self.cache.pop(next(iter(self.cache)))
        return self.cache[i]
    def read(self, n=-1):
        if n is None or n < 0: n = self.size - self.pos
        n = min(n, self.size - self.pos)
        out = bytearray()
        while n > 0:
            i, off = divmod(self.pos, self.block)
            chunk = self._block(i)[off:off + n]
            if not chunk: break
            out += chunk; self.pos += len(chunk); n -= len(chunk)
        return bytes(out)
    def readinto(self, b):
        data = self.read(len(b)); b[:len(data)] = data; return len(data)
