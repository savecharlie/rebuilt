"""The Ramesside star clock as Peter le Page Renouf printed it in 1874, copied by eye from the page images.

"Calendar of Astronomical Observations found in Royal Tombs of the XXth Dynasty", Transactions of the Society of
Biblical Archaeology 3 (1874) 400-421. https://archive.org/details/transactions03soci (pages 410-420).

One block per half month. One line per hour: hour, star, position in WORDS, position as DRAWN on his grid.
Words: M middle, Re/Le right/left eye, Ra/La ear, Rs/Ls shoulder; "?" where the words are damaged or missing.
Drawn: a..g as printed, "-" for no star, two letters where two are drawn. The words are used for everything;
Renouf himself calls the drawn grid of the tomb of Ramesses IX "absolutely worthless".
Star keys are mine. S covers his Sarit, Saret, Sar, and the two places he says it is "confounded" with Arit.
"""
STARS = dict(N0="head of the feathers of Necht", N1="the two feathers of Necht", N2="top of the sceptre or staff",
 N3="his neck or throat", N4="his breast", N5="his back", N6="his knee, leg or foot", N7="his sebekes (?)", N8="his footstool",
 A="Arit", G1="head of the Goose", G2="its rump", C="star of the Chu", S="star of Sarit", O1="head of Sahu", O2="star of Sahu",
 D1="star of Sothis", D2="train of Sothis", T1="head of the Two Stars", T2="the Two Stars", W="stars of the Water",
 L1="head of the Lion", L2="his tail", Y="the Many Stars", B="the Lute-bearer", E1="scouts of Menat", E2="Menat",
 E3="followers of Menat", H1="feet of the Hippopotamus", H2="its leg", H3="its pizzle", H4="its thigh", H5="its breast",
 H6="its tongue", H7="its two feathers")
RAW = """
0 Thoth 1
0 N1 ? -|1 N2 ? -|2 N3 M d|3 N5 M d|4 N6 Ls f|5 N8 Le e|6 A M d|7 G1 M d|8 G2 Re c|9 C M d|10 S M d|11 O1 M d|12 O2 ? -
1 Thoth 16
0 N2 Le e|1 N3 Le e|2 N5 M d|3 N6 Ls g|4 N8 M d|5 A Le e|6 G1 M d|7 G2 M d|8 C M d|9 S Le e|10 O1 M d|11 O2 M d|12 D1 Rs a
2 Paopi 1
0 N3 M d|1 N5 Le e|2 N6 M d|3 N8 M d|4 A M e|5 G1 Le e|6 G2 M ce|7 C M ce|8 S Re d|9 O1 Re b|10 O2 Re bd|11 D1 Le bd|12 T1 M -
3 Paopi 16
0 N5 M d|1 N6 M d|2 N8 M d|3 A Le e|4 G1 Le c|5 G2 M d|6 C Le e|7 S Le e|8 O1 Le d|9 O2 Ls g|10 D2 Ls a|11 T1 Rs a|12 W M d
4 Athyr 1
0 N6 M d|1 N8 M d|2 A Le e|3 G1 Le e|4 G2 M d|5 C M d|6 S M d|7 O1 M d|8 O2 Re c|9 D2 Le e|10 T1 M d|11 W M d|12 L1 M d
5 Athyr 16
0 N8 M d|1 A Le e|2 G1 M d|3 G2 M d|4 C M d|5 S Re c|6 O1 M d|7 O2 Le e|8 D2 Le e|9 T1 M d|10 W M d|11 L1 M d|12 L2 M d
6 Choiak 1
0 A ? c|1 G1 M c|2 G2 Le c|3 C Ls e|4 S Ls g|5 O2 Re g|6 D2 M c|7 T1 Rs d|8 T2 Le a|9 W La e|10 L1 Ls f|11 L2 Ls g|12 Y ? g
7 Choiak 16
0 G1 M d|1 G2 M d|2 C La f|3 S La f|4 O2 M d|5 D1 Ls g|6 T2 Ls g|7 W Re c|8 L1 Re c|9 L2 Re c|10 Y M d|11 B M d|12 E1 M e
8 Tybi 1
0 G2 M d|1 S Re c|2 O1 M d|3 O2 Le e|4 D2 Re c|5 T2 Ra b|6 W Ra b|7 L1 Re c|8 L2 M d|9 Y M e|10 E1 Rs a|11 E2 Re c|12 E3 Re c
9 Tybi 16
0 O1 Ra b|1 O2 Rs a|2 D1 M d|3 T1 M d|4 T2 Ra b|5 W M d|6 L1 M d|7 L2 Le e|8 Y M d|9 E1 Rs c|10 E2 Re -|11 E3 Rs a|12 H1 Rs a
10 Mechir 1
0 O2 Rs a|1 D1 La f|2 T2 Ra b|3 W Re c|4 L1 Ra b|5 Y M b|6 B M d|7 E1 M d|8 E2 Ra d|9 E3 M b|10 H1 ? g|11 H3 ? c|12 H4 M d
12 Phamenoth 1
7 E3 Re c|8 H1 Re c|9 H2 M d|10 H3 M d|11 H4 M d|12 H5 M d
13 Phamenoth 16
1 T2 ? e|2 L2 M d|3 Y M d|4 B M d|5 E1 Le f|6 E2 La f
14 Pharmuthi 1
0 L1 M d|1 L2 Re c|2 Y Le c|3 B Le e|4 E1 Re e|5 E3 Le c|6 H1 Re c|7 H2 M d|8 H3 M d|9 H4 M d|10 H5 La f|11 H6 Ls a|12 N1 La -
15 Pharmuthi 16
0 E2 ? f|1 Y Re c|2 B Le e|3 E1 Le e|4 E3 Re c|5 H1 Re c|6 H2 M d|7 H3 M d|8 H4 Ls g|9 H5 Ls f|10 H6 Ls g|11 N0 ? f|12 N2 ? c
16 Pachons 1
0 E2 La f|1 E1 Re e|2 E2 Re c|3 E3 Re c|4 H1 M d|5 H2 M d|6 H3 La f|7 H4 Ls g|8 H5 La f|9 H7 La f|10 N0 ? f|11 N1 La a|12 N2 Ra a
17 Pachons 16
0 E1 Re c|1 E2 Le e|2 E3 Re c|3 H1 M d|4 H2 M d|5 H3 Ls g|6 H4 ? g|7 H5 ? b|8 H7 La f|9 N0 Ra b|10 N1 Ra b|11 N2 M c|12 N3 ? a
18 Payni 1
0 E2 M g|1 H1 M d|2 H2 Re c|3 H3 M d|4 H4 M d|5 H5 Re c|6 H6 Re c|7 H7 La g|8 N0 La b|9 N1 M d|10 N3 M d|11 N4 M d|12 N5 M d
19 Payni 16
0 H1 M d|1 H2 M d|2 H3 M d|3 H4 M d|4 H5 Le e|5 H6 Le e|6 H7 La f|7 N1 Ra b|8 N2 M d|9 N3 M d|10 N4 Ls g|11 N5 La f|12 N6 M d
20 Epiphi 1
0 H3 Re e|1 H4 M d|2 H5 Re c|3 H6 M d|4 H7 M d|5 N0 M de|6 N1 Re e|7 N3 M d|8 N4 M d|9 N5 M d|10 N6 Re e|11 N7 M d|12 N8 M d
21 Epiphi 16
1 H5 M d|2 H6 M d|3 H7 M d|4 N0 M d|5 N1 Le e|6 N3 M d|7 N4 M d|8 N5 M d|9 N6 M d
"""
POS = dict(M=0, Le=1, La=2, Ls=3, Re=-1, Ra=-2, Rs=-3)   # + is what the text calls LEFT
# places Renouf himself flags as made at the wrong hour or the wrong star: kept above, left out of every fit
WRONG = {(16, 0), (15, 0), (13, 1)}

def rows():
    out, col = [], None
    for l in RAW.strip().splitlines():
        if "|" not in l and len(l.split()) == 3: col = int(l.split()[0]); name = l.split(None, 1)[1]; continue
        for e in l.split("|"):
            h, s, w, g = e.split(); assert s in STARS, s
            out.append(dict(col=col, name=name, hour=int(h), star=s, word=w, grid=g, pos=POS.get(w), ok=(w in POS and (col, int(h)) not in WRONG)))
    return out

if __name__ == "__main__":
    import collections
    r = rows(); print(len(r), "entries,", sum(x["ok"] for x in r), "usable,", len({x["star"] for x in r}), "stars,", len({x["col"] for x in r}), "half months")
    print("positions, right shoulder to left shoulder:", [sum(x["ok"] and x["pos"] == p for x in r) for p in range(-3, 4)])
    # does the drawn grid agree with the words, reading a=right shoulder ... g=left shoulder?
    a = [x for x in r if x["ok"] and len(x["grid"]) == 1 and x["grid"] in "abcdefg"]
    print("drawn star agrees with the words:", sum("abcdefg".index(x["grid"]) - 3 == x["pos"] for x in a), "of", len(a))
    c = collections.Counter((x["col"], x["hour"]) for x in r); assert max(c.values()) == 1
