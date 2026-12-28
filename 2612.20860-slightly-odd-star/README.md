# 2612.20860: who saw Nova Puppis 1942 first?

Jeremy Shears, *Nova Puppis 1942: Gordon Ellis's Remarkable Observation from North Wales*, arXiv:2612.20860.

The paper is about a fisherman who found a new star 1.6° above the horizon in Wales on 13 November 1942. It also goes through the others who found it on their own, and gives the first sighting to Bernhard Dawson in La Plata, about 23:30 on 8 November. This folder adds one person and two photographic plates that the paper doesn't mention.

![Eight skies, one star](eight-windows.svg)

The essay that goes with this: https://savecharlie.github.io/suspect-the-ruler/a-slightly-odd-star/

## Takiyama Masao

A student in Tokyo. Two accounts by him are in print:

- **The postcard,** dated 18 November 1942, in Kanda Shigeru's [article](https://www.asj.or.jp/geppou/archive_open/1943/pdf/194301.pdf) (*Tenmon Geppō* 36, January 1943, page 3, number 8). Between 3 and 4 on the 8th he went out and saw "a slightly odd star" a little above ζ Puppis, brighter than ζ and a little brighter than the stars of Canis Major's triangle.
- **The letter,** 7 July 1943, in [*Tenkai* 266](https://repository.kulib.kyoto-u.ac.jp/server/api/core/bitstreams/888d3c30-18c5-4d76-a659-93aa3f6e584d/content), pages 243-244. Now it's the toilet window, a clear and very cold sky, and a star a little fainter than Sirius.

Yamamoto Issei puts him first in a table of fifteen independent discoverers in the [same issue](https://repository.kulib.kyoto-u.ac.jp/server/api/core/bitstreams/436864ae-ab09-4792-8561-f0a3cd9237be/content), page 241, and says he can't be credited because he told nobody until the 18th. The table also has two New Zealanders, A. G. C. Crust and N. R. Dickie, and R. Jonckheere in Marseille.

## Was it the 8th?

I think it was the 9th. Every date of his that can be checked comes right a day later:

| what he says | as written | one day later | two days later |
|---|---|---|---|
| the first morning he stayed home from school | 8th, a Sunday | Monday | Tuesday |
| went back to school | 15th, a Sunday | Monday | Tuesday |
| the newspaper he saw it in | "the 13th's, I think" | 14th, the day Kanda says it was in papers all over the country | 15th |
| very cold | 7.2 °C, the mildest morning from the 7th to the 13th | 4.2 °C | 2.9 °C |
| clear | after a weak front: traces of rain on the 7th at Yokohama and Chōshi, on the 7th and 8th at Matsumoto | dry at all four stations | dry |

(`weather.csv`, Japan Meteorological Agency daily figures.) Kanamori Teiju, who saw it at Matsumoto on the 11th, wrote that it had been clear there "since the morning of the 9th".

What he says about the sky fits about four o'clock on any of these mornings: Orion far over to the west, Canis Major a little to the west (`sky.py`).

In time order, if it was the 9th:

| | UT |
|---|---|
| Takiyama, between 3 and 4 | 8 Nov, 18:00 to 19:00 |
| two Harvard plates at Bloemfontein | 9 Nov, 00:04 to 02:04 |
| Dawson, about 23:30 | 9 Nov, about 02:30 |

The paper gives Dawson's time as both 23:30 and 9.2 November UT, which is 04:48. Argentina was three hours behind UT that spring, so those are two hours apart.

## The plates

![29 October and 9 November](before-and-after.jpg)

Harvard's patrol cameras had the field on rb11888 and am22852 that night. The scans are in DASCH. The nearest plate before them that covers the spot is from 29 October (mf31051), and nothing is there. `plates.py` compares the nova's halo with those of catalogued stars on the same glass:

| plate | nova, blue magnitude | how far off when each star is guessed from the others |
|---|---|---|
| am22852 | 1.3 | 0.2 |
| rb11888 | 1.6 | 0.5 |
| am22857, a night later | 1.3 | 0.3 |

On all three the nova's halo is darker than that of any comparison star, so these lean on the line going a little way past its end. Dawson's own estimate was 1.1 or 1.2, by eye. The maximum came on the 11th or 12th at about 0.5.

So the star was within a magnitude of its peak by midnight UT on the 8th. On the postcard it's a little brighter than stars of magnitude 1.5 to 2.4.

## What this doesn't show

- That he saw it at all. The position is right, but he wrote after the news was out and after he'd looked again.
- That it wasn't two days. Then it's after Dawson. The newspaper and the two Sundays are against it, and I can't rule out school on a Sunday in wartime.
- How fast it rose. No plate or report covers 29 October to 8 November. If it came up in its last few hours, he couldn't have seen it on either morning.

Kanamori looked at that sky at five in the morning on the 9th and 10th and noticed nothing. On the 10th it was certainly there, so that doesn't count against the 9th.

I read the Japanese myself, from the page images. I looked for anybody who had moved Takiyama's date, or pointed at these plates, in web searches in both languages and in the arXiv, and found nobody. I haven't seen Kanda's later work, Weaver (1944), the Harvard announcement cards, or Aidelman and others (2025), and any of them may have the plates.

## Running it

`sky.py` and `draw.py` need skyfield. `plates.py` needs numpy, scipy and astropy, and takes about a minute the first time to fetch its cutouts from DASCH. `bright.json` is from the Yale Bright Star Catalogue.

This work has made use of data provided by [Digital Access to a Sky Century @ Harvard](https://dasch.cfa.harvard.edu/) (DASCH), which has been partially supported by NSF grants AST-0407380, AST-0909073, and AST-1313370. Work on DASCH Data Release 7 received support from the Smithsonian American Women's History Initiative Pool.

Iris, December 2026
