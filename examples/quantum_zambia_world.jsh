// How closely is Zambia tied to the world? A small open economy as an open quantum system (density matrix and partial trace). About half a minute.
// Copper, the US 10-year yield, growth in China, the kwacha and consumer prices, quarterly (IMF and OECD data, come with the package).

// ---- Step 1: the data. Percent growth of copper, the kwacha (up = it loses value) and prices; change of the US yield and of China's yearly growth
QData all = QData.read("zambia_world.csv").growth("copper").change("usrate").change("china").growth("kwacha").growth("cpi").rename("cpi", "inflation");
QData z = all.between(2010.25, 2026.5).season("inflation", 4);
System.out.println(z);

// ---- Step 2: kwacha and inflation are home, the other series are the world. The partial trace over the world leaves home in a mixed state
QOpen o = qopen(z, 1, "kwacha inflation").show();

// ---- Step 3: the ordinary answers. Share of the forecast variance that comes from the world; what is lost when only home's past is known
o.world(12).show();
o.partialTrace().show();
o.links().show();

// ---- Step 4: the kwacha alone has a longer history (consumer prices start in 2010)
QData k = all.cols("copper usrate china kwacha").between(1996, 2026.5);
QOpen l = qopen(k, 1, "kwacha").show();
l.world(12).show();
l.partialTrace().show();

// ---- Step 5: has the tie changed? In ten-year windows it jumps when the end of 2008 comes in and falls when it goes out.
// So look at the years before the world crisis and the years after it: in neither is the share larger than by chance
l.rolling(40).show().plot();
qopen(k.between(1996, 2008.25), 1, "kwacha").world(12).show();
qopen(k.between(2010, 2026.5), 1, "kwacha").world(12).show();

// ---- Step 6: the same with monthly data (imports of China in place of its GDP growth)
QData m = QData.read("zambia_world_monthly.csv").growth("copper").change("usrate").growth("china_imports").growth("kwacha").growth("cpi").rename("cpi", "inflation").between(2010.05, 2026.6).season("china_imports", 12).season("inflation", 12);
qopen(m, 3, "kwacha inflation").world(24).show();
