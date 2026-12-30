"""Hash the ordered columns, equations, normalization and each inequality prefix."""
from hashlib import sha256
import json

PREFIXES = {
    131138: '78205e85e641a6300df0ff3e4dd474ffbd50f50c6c80a719747ca617c00ea566',
    151386: '24cc4fdf5e622f31ccfd3c19df3a924e47aae04506cd685c6141c6370e4ec4eb',
    153767: 'b0aa593bc86b349de1981513280f2c0f4a155f7dd343544d93a776663714485f',
    153774: 'f3cfd123ca226ed4f2e7e172593be9231d24b758e676a992ab105ee610f06865',
    158984: 'cbba3fdc54d1327458ec5849d535a7ff825b4a4c09ab2c1f8a251d604234c8f7',
    159814: '49eabeebcc0d0e2243ca690f98422d11991e8d4b4b639e6dd00eb31b893f2eba',
    160801: '68b15e795cd5951e271f3832a136469ac79a58f85c04ccf7fa96b8fff4b0cb38',
    165301: 'a116c332015c9e6d5fbd95b71ba5c8cc0271b73d7aed7294e420de8284c7b30e',
    165400: '0ccba0f0c3e077e6b1e9189b2545ebdbd8c1410bf9ae6916ad0e2f04fff050c8',
    165452: '465c29efe904683879116666d4170366a37b76b5b61d1b9f08ddf127af2a05f4',
    165453: 'f498945b32ba067b6ac0997f5fbd14798cf5fd7e896c54021235e3869a071a17',
    170833: '7af6163eda69f34e4b27941491388bd61b2db31ebc16f21399ff5bef372e99e7',
    170834: '02b84d8aae983504bd102f839995c14375e742b2a481e8809d929f3cdb883e9b',
    170835: 'c4c93591434015e14756a839041811d3270d9d7615ac87b875a513b90f38d381',
    170836: 'dbb0cd848efa8165d9fe6113bf57d84ba379ae0e66a6eaab0529ca9145dbbccd',
    170837: '71f576c190ec9addd8c1a10de0ee459f865827f6f1154f664f6853f9e8225313',
    170838: '20639b88c03f8a9d19c6957eb0d56c35ae8e37632c96a4f71d6ebcd4cb1af7cf',
    170839: '815744772bbc466004e2e33d4f2ca093cd9d29ba5d2fef8527d428d2bc28ca38',
    170953: '47794dee48ff3da4c95f29abdd2e219130aedc94aa6e9e15ef733396a0f9873c',
    170954: '43c0cd2ed37b6d86ab3a24912d3817facdef665fc96ab8592b8605a0fa699b63',
    170955: '9a269185e0662d323bb82b180e6ead2ac7cba4c385cb00ae45834c3299c34198',
    170956: '584bd3916f8f2c846f3e622b90b8f1f8f40ae8dd8e3fa10c651c49bf12088225',
    171007: '465f08407d5d8d90e4a472726033054082503b0934f40b73e605ad40e9bb0e57',
    171079: '6354c880945a0378049eb672a05b3ce4ecc7a9e84468e59910fddce2a3e9b77f',
    171154: '4620d1ff4fb46c8300ed06e113e553d531dc7c9fbccb1ca329776201b6df0ddb',
    171239: '7cd5d99aaedf0a73682832008376cdeb3b6f49025d616d0fb3efc4c8314bb599',
    171312: 'fad7c418757bd101271076a066b1ce7255f8769875c8e3b07cb0365dec3b6d3f',
}


def digests(s):
    h = sha256()

    def feed(value):
        h.update(json.dumps(value, separators=(',', ':'), ensure_ascii=True).encode('ascii'))
        h.update(b'\n')

    # Column IDs, not the iteration order of a map, determine the serialization.
    assert sorted(s.k.values()) == list(range(len(s.k)))
    assert s.onevec == {s.one: 1}
    feed(['32/5-v1', s.one, s.y, sorted(s.k, key=s.k.get), len(s.eq)])
    for row in s.eq:
        feed(sorted(row.items()))
    feed(sorted(s.onevec.items()))
    hashes = {}
    for end, row in enumerate(s.rows, 1):
        feed(sorted(row.items()))
        if end in PREFIXES:
            hashes[end] = h.hexdigest()
    return hashes


def check(s):
    fingerprints = digests(s)
    for n, digest in PREFIXES.items():
        if n <= len(s.rows):
            assert fingerprints[n] == digest, f"Ordered matrix mismatch at {n}"
    assert len(s.rows) in fingerprints, "Unregistered matrix length"
    print("Ordered matrix SHA-256 PASS", len(s.rows), fingerprints[len(s.rows)], flush=True)
