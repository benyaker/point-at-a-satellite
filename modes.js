"use strict";
// Planes and planets. Uses the helpers in core.js. Angles are degrees, times are milliseconds (UTC).
const FOOT = 0.0003048, KNOT = 1.852; // km, km/h
function earthPoint(lat, lon, km) { // WGS84, turning with the Earth
  const la = lat * RAD, lo = lon * RAD, e2 = 0.00669437999014, n = 6378.137 / Math.sqrt(1 - e2 * Math.sin(la) ** 2);
  return [(n + km) * Math.cos(la) * Math.cos(lo), (n + km) * Math.cos(la) * Math.sin(lo), (n * (1 - e2) + km) * Math.sin(la)];
}
// Direction and distance from your place to something in the air. Your own height matters here: Denver is a mile up.
function lookAt(place, lat, lon, km) {
  const a = earthPoint(place.lat, place.lon, place.km || 0), b = earthPoint(lat, lon, km), d = b.map((x, i) => x - a[i]), far = Math.max(Math.hypot(...d), 1e-6), la = place.lat * RAD, lo = place.lon * RAD;
  return { km: far, v: [(-Math.sin(lo) * d[0] + Math.cos(lo) * d[1]) / far, (-Math.sin(la) * Math.cos(lo) * d[0] - Math.sin(la) * Math.sin(lo) * d[1] + Math.cos(la) * d[2]) / far, (Math.cos(la) * Math.cos(lo) * d[0] + Math.cos(la) * Math.sin(lo) * d[1] + Math.sin(la) * d[2]) / far] };
}
function planeAt(p, seconds) { // carry a plane forward along its last known course
  const km = Math.max(0, p.feet + (p.climb || 0) * Math.min(seconds, 30) / 60) * FOOT;
  if (p.track === null || !p.knots) return { lat: p.lat, lon: p.lon, km };
  const d = p.knots * KNOT * seconds / 3600 / 6371, t = p.track * RAD, la = p.lat * RAD, s = Math.sin(la) * Math.cos(d) + Math.cos(la) * Math.sin(d) * Math.cos(t);
  return { lat: Math.asin(s) / RAD, lon: mod(p.lon + Math.atan2(Math.sin(t) * Math.sin(d) * Math.cos(la), Math.cos(d) - Math.sin(la) * s) / RAD + 180, 360) - 180, km };
}
const planeKind = p => p.size === "A7" ? "helicopter" : p.size === "A1" || p.size === "B1" || p.size === "B4" ? "small" : "jet";
const planeRange = p => planeKind(p) === "jet" ? 40 : 12; // km, roughly how far off you can still pick one out in clear air
const calm = s => s.replace(/\b[A-Z]{4,}\b/g, w => w[0] + w.slice(1).toLowerCase()); // the lists shout
function modelName(p) {
  if (p.model) return calm(p.model);
  return planePicture(p)?.[1] || p.type || "";
}
const planePicture = p => p.type && PLANES.find(x => x[0].split(" ").includes(p.type));

// Where the planets are: JPL's approximate orbits, good for 1800 to 2050. https://ssd.jpl.nasa.gov/planets/approx_pos.html
// Size of orbit (AU), its stretch, tilt, longitude, closest point, crossing point; then the change of each per century
const ORBITS = {
  mercury: [0.38709927, 0.20563593, 7.00497902, 252.2503235, 77.45779628, 48.33076593, 0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081],
  venus: [0.72333566, 0.00677672, 3.39467605, 181.9790995, 131.60246718, 76.67984255, 0.0000039, -0.00004107, -0.0007889, 58517.81538729, 0.00268329, -0.27769418],
  earth: [1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0, 0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0],
  mars: [1.52371034, 0.0933941, 1.84969142, -4.55343205, -23.94362959, 49.55953891, 0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343],
  jupiter: [5.202887, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909, -0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106],
  saturn: [9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448, -0.0012506, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794],
  uranus: [19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.9542763, 74.01692503, -0.00196176, -0.00004397, -0.00242939, 428.48202785, 0.40805281, 0.04240589],
  neptune: [30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574, 0.00026291, 0.00005105, 0.00035372, 218.45945325, -0.32241464, -0.00508664],
};
const AU = 149597870.7;
function aroundSun(name, ms) { // AU
  const T = days2000(ms) / 36525, o = ORBITS[name], [a, e, i, L, w, n] = [0, 1, 2, 3, 4, 5].map(k => o[k] + o[k + 6] * T), M = mod(L - w, 360) * RAD; let E = M + e * Math.sin(M);
  for (let k = 0; k < 8; k++) E -= (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
  const x = a * (Math.cos(E) - e), y = a * Math.sqrt(1 - e * e) * Math.sin(E), p = (w - n) * RAD, N = n * RAD, I = i * RAD, u = x * Math.cos(p) - y * Math.sin(p), v = x * Math.sin(p) + y * Math.cos(p);
  return [u * Math.cos(N) - v * Math.sin(N) * Math.cos(I), u * Math.sin(N) + v * Math.cos(N) * Math.cos(I), v * Math.sin(I)];
}
function planetPosition(name, ms) { // from the Earth's center, km, where it was when its light left
  const earth = aroundSun("earth", ms); let d, far = 0;
  for (let k = 0; k < 3; k++) { d = aroundSun(name, ms - far * 499004.784).map((x, i) => x - earth[i]); far = Math.hypot(...d); }
  const days = days2000(ms); return eclipticToSky(Math.atan2(d[1], d[0]) / RAD + 1.39697 * days / 36525, Math.asin(d[2] / far) / RAD, far * AU, days);
}
const bodyPosition = (id, ms) => id === "sun" ? sunPosition(ms) : id === "moon" ? moonPosition(ms) : planetPosition(id, ms);
function crossing(id, ms, lat, lon) { // next time it rises or sets, or null within a day
  const up = t => elOf(direction(bodyPosition(id, t), t, lat, lon).v) + 0.57 > 0, now = up(ms), step = 600000; // air bends light, so things show about half a degree early
  for (let t = ms + step; t <= ms + 90000000; t += step) if (up(t) !== now) { let a = t - step, b = t; while (b - a > 20000) { const m = (a + b) / 2; up(m) === now ? a = m : b = m; } return b; }
  return null;
}
const PLANETS = [
  { id: "moon", name: "Moon", wide: 3475, eye: true, fact: "The only other world people have walked on.", pic: ["FullMoon2010.jpg", "Photo of a full moon", "Gregory H. Revera, CC BY-SA 3.0"] },
  { id: "mercury", name: "Mercury", wide: 4879, eye: true, fact: "The smallest planet. A year there takes 88 days.", pic: ["Mercury in true color.jpg", "Photo from the MESSENGER spacecraft", "NASA/Johns Hopkins APL/Arizona State University/Carnegie Institution, public domain"] },
  { id: "venus", name: "Venus", wide: 12104, eye: true, fact: "The brightest planet. Its surface is hot enough to melt lead.", pic: ["Venus-real color.jpg", "Photo from the Mariner 10 spacecraft", "NASA or Ricardo Nunes, public domain"] },
  { id: "mars", name: "Mars", wide: 6779, eye: true, fact: "Look for a reddish dot. Rust in its soil gives it that color.", pic: ["OSIRIS Mars true color.jpg", "Photo from the Rosetta spacecraft", "ESA & MPS for OSIRIS Team, CC BY-SA 3.0 IGO"] },
  { id: "jupiter", name: "Jupiter", wide: 139820, eye: true, fact: "The biggest planet. Steady binoculars can show its four large moons.", pic: ["Jupiter and its shrunken Great Red Spot.jpg", "Photo from the Hubble telescope", "NASA, ESA and A. Simon, public domain"] },
  { id: "saturn", name: "Saturn", wide: 116460, eye: true, fact: "A small telescope is enough to see its rings.", pic: ["Saturn during Equinox.jpg", "Photo from the Cassini spacecraft", "NASA, public domain"] },
  { id: "uranus", name: "Uranus", wide: 50724, eye: false, fact: "It spins on its side.", pic: ["Uranus2.jpg", "Photo from the Voyager 2 spacecraft", "NASA/JPL-Caltech, public domain"] },
  { id: "neptune", name: "Neptune", wide: 49244, eye: false, fact: "The farthest planet. One trip around the sun takes 165 years.", pic: ["Neptune Full.jpg", "Photo from the Voyager 2 spacecraft", "NASA, public domain"] },
];
const wikimedia = (file, what, credit) => ({ src: "https://commons.wikimedia.org/wiki/Special:FilePath/" + encodeURIComponent(file) + "?width=500", page: "https://commons.wikimedia.org/wiki/File:" + encodeURIComponent(file.replace(/ /g, "_")), what, credit });
// Plane types: codes the planes send, name, a photo on Wikimedia Commons, credit
const PLANES = [
  ["A318 A319 A320 A321", "Airbus A320 family", "Airbus A320-214, Airbus Industrie JP7617615.jpg", "Pedro Aragão, CC BY-SA 3.0"],
  ["A19N A20N A21N", "Airbus A320neo family", "IndiGo Airbus A320neo F-WWDG (to VT-ITI) (28915135713).jpg", "BriYYZ from Toronto, Canada, CC BY-SA 2.0"],
  ["BCS1 BCS3", "Airbus A220", "Airbus A220-300.jpg", "Romain COUPY, CC BY-SA 4.0"],
  ["A306 A30B", "Airbus A300", "Iran Air Airbus A300-605R; EP-IBD@FRA;06.07.2011 603ks (5915220574).jpg", "Aero Icarus from Zürich, Switzerland, CC BY-SA 2.0"],
  ["A310", "Airbus A310", "Air Transat A310 (C-GTSF) @ LHR, Aug 2009.jpg", "Konstantin Von Wedelstaedt, GFDL 1.2"],
  ["A332 A333", "Airbus A330", "Delta Air Lines Airbus A330-300 N830NW departing Boston July 2026 1.jpg", "4300streetcar, CC BY 4.0"],
  ["A338 A339", "Airbus A330neo", "Airbus A330neo F-WTTN 37.jpg", "New York-air, CC BY-SA 4.0"],
  ["A342 A343 A345 A346", "Airbus A340", "Frankfurt Airport Lufthansa Airbus A340-313 D-AIGY (DSC02566).jpg", "MarcelX42, CC BY-SA 4.0"],
  ["A359 A35K", "Airbus A350", "EGLF - Airbus A350-941 - F-WZNW.jpg", "Steve Lynes, CC BY 2.0"],
  ["A388", "Airbus A380", "A6-EDY A380 Emirates 31 jan 2013 jfk (8442269364) (cropped).jpg", "Maarten Visser from Capelle aan den IJssel, Nederland, CC BY-SA 2.0"],
  ["B712", "Boeing 717", "Delta Air Lines, N991AT, Boeing 717-23S (49593115578).jpg", "Anna Zvereva from Tallinn, Estonia, CC BY-SA 2.0"],
  ["B733 B734 B735", "Boeing 737 Classic", "Classic Colors Southwest Airlines N648SW Boeing 737-3H4 SJC.jpg", "Dylan Ashe from San Jose, USA, CC BY-SA 2.0"],
  ["B736 B737 B738 B739", "Boeing 737 Next Generation", "Delta Boeing 737-800 N371DA departing Boston June 2025.jpg", "4300streetcar, CC BY 4.0"],
  ["B37M B38M B39M B3XM", "Boeing 737 MAX", "Alaska 737 Max 9.jpg", "KirkXWB, CC BY-SA 4.0"],
  ["B741 B742 B744", "Boeing 747", "B-747 Iberia.jpg", "Iberia Airlines, CC BY 2.0"],
  ["B748", "Boeing 747-8", "D-ABYT at FRA.jpg", "Juke Schweizer, CC BY-SA 4.0"],
  ["B752 B753", "Boeing 757", "Delta 757-200 N713TW on final approach to Boston Dec 2024 2.jpg", "4300streetcar, CC BY 4.0"],
  ["B762 B763 B764", "Boeing 767", "Delta Air Lines B767-332 N130DL.jpg", "Richard Snyder, CC BY-SA 2.0"],
  ["B772 B773 B77L B77W", "Boeing 777", "Cathay Pacific Boeing 777-200; B-HNL@HKG.jpg", "Aero Icarus from Zürich, Switzerland, CC BY-SA 2.0"],
  ["B788 B789 B78X", "Boeing 787 Dreamliner", "Japan Airlines Boeing 787-9 JA867J after departing Runway 33L Boston Feb 2025 3.jpg", "4300streetcar, CC BY 4.0"],
  ["MD11", "McDonnell Douglas MD-11", "McDonnell Douglas MD-11P KLM PH-KCC.jpg", "Björn Strey, CC BY-SA 2.0"],
  ["MD82 MD83 MD88", "McDonnell Douglas MD-80", "MD83 Aircraft of TezJet.jpg", "AKS.9955, CC0"],
  ["E170 E75L E75S E190 E195", "Embraer E-Jet family", "KLM Cityhopper - Embraer 190LR - AN2571563.jpg", "Richard Vandervord, CC BY-SA 4.0"],
  ["E290 E295", "Embraer E-Jet E2 family", "Widerøe, LN-WEA, Embraer E190-E2 @ HEL.jpg", "Valentin Hintikka from Finland, CC BY 2.0"],
  ["E135 E145 E45X E35L", "Embraer ERJ family", "Embraer ERJ-145LU, Air France (Regional Compagnie Aerienne) JP6914566.jpg", "Aldo Bidini, GFDL 1.2"],
  ["CRJ1 CRJ2", "Bombardier CRJ100/200", "N466SW LAX (30314755488).jpg", "ERIC SALARD from PARIS, FRANCE, CC BY-SA 2.0"],
  ["CRJ7 CRJ9 CRJX", "Bombardier CRJ700 series", "EC-JTU (8544702097).jpg", "Mark Harkin, CC BY 2.0"],
  ["DH8A DH8B DH8C DH8D", "De Havilland Canada Dash 8", "Hamburg Airport Widerøe Bombardier DHC-8-402Q LN-WDR (DSC08713).jpg", "MarcelX42, CC BY-SA 4.0"],
  ["AT72 AT75 AT76", "ATR 72", "F-WWEZ (948) ATR.72-212A(500) FlyFireFly TLS 30AUG11 (6097869500) (cropped).jpg", "Ken Fielding, CC BY-SA 3.0"],
  ["AT43 AT45 AT46", "ATR 42", "ATR 42-500 Hop! (HOP) F-GPYK - MSN 537 (10276128103).jpg", "Laurent ERRERA from L'Union, France, CC BY-SA 2.0"],
  ["C150 C152", "Cessna 150", "Cessna 150M (cropped).jpg", "John Davies, GFDL 1.2"],
  ["C172 C72R", "Cessna 172", "Cessna 172S Skyhawk SP, Private JP6817606.jpg", "Peter Bakema, GFDL 1.2"],
  ["C182", "Cessna 182 Skylane", "Cessna182t skylane n2231f cotswoldairshow 2010 arp.jpg", "Adrian Pingstone (Arpingstone), public domain"],
  ["C208", "Cessna 208 Caravan", "Iraqi Air Force Cessna 208 Caravan training mission.jpg", "Lt. Col. Scott Voskovitch, public domain"],
  ["C206", "Cessna 206", "Cessna.206h.stationair2.arp.jpg", "Arpingstone, public domain"],
  ["P28A P28B P28R", "Piper PA-28 Cherokee", "G-AVRZ Piper PA-28-180 Cherokee C at Northrepps.jpg", "Mike Burdett, CC BY-SA 2.0"],
  ["P32R", "Piper PA-32R", "PiperSaragtogaIITC.jpg", "FlugKerl2, CC BY-SA 3.0"],
  ["PA34", "Piper PA-34 Seneca", "Piper PA-34 Naples run (cropped).jpg", "Sky Larson, CC BY-SA 2.0"],
  ["SR20", "Cirrus SR20", "CIRRUS DESIGN CORP SR20 N345BS (2059) (5056614400).jpg", "Tomás Del Coro from Las Vegas, Nevada, USA, CC BY-SA 2.0"],
  ["SR22 S22T", "Cirrus SR22", "Cirrus SR-22 G3 GTS AN1594917.jpg", "Alan Lebeda, GFDL 1.2"],
  ["BE33 BE35 BE36 B36T", "Beechcraft Bonanza", "Beech Bonanza Takeoff (5517383917).jpg", "Bill Larkins, CC BY-SA 2.0"],
  ["BE55 BE58", "Beechcraft Baron", "Beechcraft Baron 58.jpg", "San Diego Air & Space Museum Archives, public domain"],
  ["BE20 B350 BE30", "Beechcraft Super King Air", "Royal Air Force King Air B200 Training Aircraft MOD 45153010.jpg", "Gordon Elias, OGL v1.0"],
  ["DA40", "Diamond DA40 Diamond Star", "Diamond DA40 (8736184864).jpg", "bomberpilot, CC BY-SA 2.0"],
  ["PC12", "Pilatus PC-12", "Pilatus PC-12-45, Royal Flying Doctor Service AN0636290.jpg", "Chris Finney, GFDL 1.2"],
  ["C56X", "Cessna Citation Excel", "Cessna 560XL Citation XLS.jpg", "Gerry Stegmeier, GFDL 1.2"],
  ["C25A C25B C25C C525", "Cessna CitationJet/M2", "OO-FLN.JPG", "Alf van Beem, CC0"],
  ["C750", "Cessna Citation X", "N975QS 2002 Cessna 750 C-N 750-0175 Citation X (7039507775).jpg", "Tomás Del Coro from Las Vegas, Nevada, USA, CC BY-SA 2.0"],
  ["C700", "Cessna Citation Longitude", "N336ML (3 Nov 2023).jpg", "Dltl2010, CC0"],
  ["E55P", "Embraer Phenom 300", "Embraer 505 Phenom 300, Aerojet JP7625910.jpg", "Aktug Ates, GFDL 1.2"],
  ["E50P", "Embraer Phenom 100", "Embraer EMB-500 Phenom 100 AN1695056.jpg", "Alan Lebeda, GFDL 1.2"],
  ["CL30 CL35", "Bombardier Challenger 300", "Bombardier BD-100-1A10 Challenger 300 AN1704544.jpg", "Igor Dvurekov, CC BY-SA 3.0"],
  ["CL60", "Bombardier Challenger 600 series", "OH-WII CL604 pvt (7950005490).jpg", "Maarten Visser from Capelle aan den IJssel, Nederland, CC BY-SA 2.0"],
  ["GLEX GL5T", "Bombardier Global Express", "2010-07-08 BD700 Tyrolean OE-IGS EDDF 03.jpg", "Wo st 01, CC BY-SA 3.0 de"],
  ["GLF6", "Gulfstream G650", "G-ULFS Gulfstream G650 CVT 05-05-16 (27046023031) (cropped).jpg", "Rob Hodgkins, CC BY-SA 2.0"],
  ["GLF4", "Gulfstream IV", "G4-1 (Gulfstream).jpg", "NOAA, public domain"],
  ["GLF5", "Gulfstream V", "Gulfstream Aerospace G-V Gulfstream V AN0811210.jpg", "John Davies - CYOW Airport Watch, GFDL 1.2"],
  ["F2TH", "Dassault Falcon 2000", "20130519190713!2010-07-15 Falcon2000 private N671WM EDDF 01 (cropped).jpg", "Wo st 01, CC BY-SA 3.0"],
  ["F900", "Dassault Falcon 900", "Spanish Air Force Dassault Falcon 900B.jpg", "Luc Verkuringen, CC BY 3.0"],
  ["LJ45", "Learjet 45", "Bombardier Learjet 45 Gama Aviation (GMA) G-ZXZX - MSN 45-005 (5590120278).jpg", "Laurent ERRERA from L'Union, France, CC BY-SA 2.0"],
  ["LJ60", "Learjet 60", "Bombardier.learjet60.oe-gtf.arp.jpg", "Adrian Pingstone, public domain"],
  ["B407", "Bell 407", "Nassau County Police Bell 407.jpg", "Robert Kowal, CC BY-SA 2.0"],
  ["B06", "Bell 206", "LAPD Bell 206 Jetranger.jpg", "Matthew Field, CC BY 2.5"],
  ["B429", "Bell 429 GlobalRanger", "8-19-11 NEW 2010 MERCY FLIGHT 5 AT WCCH (modified).jpg", "Jim Duell, CC BY-SA 4.0"],
  ["R44", "Robinson R44", "Robinson R44 II (cropped).jpg", "D. Miller, CC BY 2.0"],
  ["R22", "Robinson R22", "R22 N4044D (cropped).jpg", "Jeroen Stroes Aviation Photography, CC BY 2.0"],
  ["S76", "Sikorsky S-76", "Pesca 1 (3737941060).jpg", "Contando Estrelas from Vigo, España / Spain, CC BY-SA 2.0"],
  ["H60", "Sikorsky UH-60 Black Hawk", "National-Guard-UH-60-Black-Hawk-operations-at-Fort-McCoy.jpg", "147th Aviation Regiment, public domain"],
  ["AS50", "Eurocopter AS350 Écureuil", "RAN squirrel helicopter at melb GP 08.jpg", "fir0002, flagstaffotos.com.au, GFDL 1.2"],
  ["EC35", "Eurocopter EC135", "EC-135 - RIAT 2011 (6199185182).jpg", "Tim Felce (Airwolfhound), CC BY-SA 2.0"],
  ["EC45", "Eurocopter EC145", "Stanford EC145.jpg", "Greg Kramer, CC BY-SA 2.0"],
  ["A139", "AgustaWestland AW139", "Augusta Westland AW-139 EC-KXA de Helimer, Salvamento Marítimo (cropped).jpg", "Contando Estrelas, CC BY-SA 4.0"],
  ["C17", "Boeing C-17 Globemaster III", "C-17 test sortie.jpg", "U.S. Air Force, public domain"],
  ["C30J", "Lockheed Martin C-130J Super Hercules", "C-130J 135th AS Maryland ANG in flight.jpg", "USAF, public domain"],
  ["C130", "Lockheed C-130 Hercules", "Lockheed C-130 Hercules.jpg", "U.S. Air Force photo by Tech. Sgt. Howard Blair, public domain"],
  ["K35R", "Boeing KC-135 Stratotanker", "F-15C Eagle from the 67th Fighter Squadron at Kadena AB is refueled by a KC-135R Stratotanker from the 909th Air Refueling Squadron .jpg", "U.S. Air Force photo/Tech. Sgt. Angelique Perez, public domain"],
  ["H47", "Boeing CH-47 Chinook", "CH-47 assigned to 3rd General Support Aviation Battalion, 82nd Combat Aviation Brigade.jpg", "Sgt. Steven Galimore, CC0"],
];
