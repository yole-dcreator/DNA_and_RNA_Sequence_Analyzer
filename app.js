const sequenceInput = document.querySelector("#sequenceInput");
const fileInput = document.querySelector("#fileInput");
const dropZone = document.querySelector("#dropZone");
const strandOptions = document.querySelector("#dnaStrandOptions");
const sequenceStatus = document.querySelector("#sequenceStatus");
const emptyState = document.querySelector("#emptyState");
const results = document.querySelector("#results");
const lookupButton = document.querySelector("#lookupButton");
const lookupStatus = document.querySelector("#lookupStatus");
const lookupResult = document.querySelector("#lookupResult");

let currentAnalysis = null;

const aminoInfo = {
  A: { name: "Alanine", three: "Ala", mass: 89.09, group: "hydrophobic" },
  R: { name: "Arginine", three: "Arg", mass: 174.20, group: "basic" },
  N: { name: "Asparagine", three: "Asn", mass: 132.12, group: "polar" },
  D: { name: "Aspartic acid", three: "Asp", mass: 133.10, group: "acidic" },
  C: { name: "Cysteine", three: "Cys", mass: 121.16, group: "polar" },
  Q: { name: "Glutamine", three: "Gln", mass: 146.15, group: "polar" },
  E: { name: "Glutamic acid", three: "Glu", mass: 147.13, group: "acidic" },
  G: { name: "Glycine", three: "Gly", mass: 75.07, group: "hydrophobic" },
  H: { name: "Histidine", three: "His", mass: 155.16, group: "basic" },
  I: { name: "Isoleucine", three: "Ile", mass: 131.18, group: "hydrophobic" },
  L: { name: "Leucine", three: "Leu", mass: 131.18, group: "hydrophobic" },
  K: { name: "Lysine", three: "Lys", mass: 146.19, group: "basic" },
  M: { name: "Methionine", three: "Met", mass: 149.21, group: "hydrophobic" },
  F: { name: "Phenylalanine", three: "Phe", mass: 165.19, group: "hydrophobic" },
  P: { name: "Proline", three: "Pro", mass: 115.13, group: "hydrophobic" },
  S: { name: "Serine", three: "Ser", mass: 105.09, group: "polar" },
  T: { name: "Threonine", three: "Thr", mass: 119.12, group: "polar" },
  W: { name: "Tryptophan", three: "Trp", mass: 204.23, group: "hydrophobic" },
  Y: { name: "Tyrosine", three: "Tyr", mass: 181.19, group: "polar" },
  V: { name: "Valine", three: "Val", mass: 117.15, group: "hydrophobic" },
};

const codonTable = {
  UUU: "F", UUC: "F", UUA: "L", UUG: "L",
  UCU: "S", UCC: "S", UCA: "S", UCG: "S",
  UAU: "Y", UAC: "Y", UAA: "Stop", UAG: "Stop",
  UGU: "C", UGC: "C", UGA: "Stop", UGG: "W",
  CUU: "L", CUC: "L", CUA: "L", CUG: "L",
  CCU: "P", CCC: "P", CCA: "P", CCG: "P",
  CAU: "H", CAC: "H", CAA: "Q", CAG: "Q",
  CGU: "R", CGC: "R", CGA: "R", CGG: "R",
  AUU: "I", AUC: "I", AUA: "I", AUG: "M",
  ACU: "T", ACC: "T", ACA: "T", ACG: "T",
  AAU: "N", AAC: "N", AAA: "K", AAG: "K",
  AGU: "S", AGC: "S", AGA: "R", AGG: "R",
  GUU: "V", GUC: "V", GUA: "V", GUG: "V",
  GCU: "A", GCC: "A", GCA: "A", GCG: "A",
  GAU: "D", GAC: "D", GAA: "E", GAG: "E",
  GGU: "G", GGC: "G", GGA: "G", GGG: "G",
};

const dnaTemplateToMrna = { A: "U", T: "A", C: "G", G: "C" };

function escapeHtml(value) {
  return value.replace(/[&<>"']/g, (char) => ({
    "&": "&amp;",
    "<": "&lt;",
    ">": "&gt;",
    '"': "&quot;",
    "'": "&#039;",
  }[char]));
}

function cleanSequence(raw) {
  return raw
    .split(/\r?\n/)
    .filter((line) => !line.trim().startsWith(">"))
    .join("")
    .replace(/[\s0-9]/g, "")
    .toUpperCase();
}

function detectSequence(sequence) {
  if (!sequence) {
    return { type: "empty", invalidChars: [] };
  }

  const uniqueInvalid = [...new Set(sequence.replace(/[ACGTU]/g, "").split("").filter(Boolean))];
  if (uniqueInvalid.length > 0) {
    return { type: "invalid", invalidChars: uniqueInvalid };
  }

  const hasT = sequence.includes("T");
  const hasU = sequence.includes("U");
  if (hasT && hasU) {
    return { type: "invalid-mixed", invalidChars: ["T and U together"] };
  }
  if (hasU) return { type: "RNA", invalidChars: [] };
  return { type: "DNA", invalidChars: [] };
}

function transcribe(sequence, type, strandType) {
  if (type === "RNA") return sequence;
  if (strandType === "template") {
    return sequence.split("").map((base) => dnaTemplateToMrna[base]).join("");
  }
  return sequence.replaceAll("T", "U");
}

function translateMrna(mrna) {
  const codons = [];
  for (let index = 0; index + 2 < mrna.length; index += 3) {
    const codon = mrna.slice(index, index + 3);
    const symbol = codonTable[codon] || "?";
    codons.push({
      codon,
      position: index / 3 + 1,
      symbol,
      isStart: codon === "AUG",
      isStop: symbol === "Stop",
    });
  }

  const firstStart = codons.findIndex((item) => item.isStart);
  const startIndex = firstStart >= 0 ? firstStart : 0;
  const chain = [];
  const usedCodons = [];

  for (let index = startIndex; index < codons.length; index += 1) {
    const item = codons[index];
    usedCodons.push(item);
    if (item.isStop) break;
    if (item.symbol !== "?") chain.push(item.symbol);
  }

  return {
    codons,
    chain,
    proteinSequence: chain.join(""),
    startMode: firstStart >= 0 ? "first AUG start codon" : "first complete codon because no AUG start codon was found",
    leftover: mrna.length % 3,
    usedCodons,
  };
}

function characterizeProtein(chain) {
  const counts = { hydrophobic: 0, polar: 0, acidic: 0, basic: 0 };
  const frequency = {};
  let mass = 18.015;

  chain.forEach((symbol) => {
    const info = aminoInfo[symbol];
    if (!info) return;
    counts[info.group] += 1;
    frequency[symbol] = (frequency[symbol] || 0) + 1;
    mass += info.mass - 18.015;
  });

  const netChargeHint = counts.basic - counts.acidic;
  let chargeText = "roughly balanced";
  if (netChargeHint > 0) chargeText = "more positively charged";
  if (netChargeHint < 0) chargeText = "more negatively charged";

  return { counts, frequency, mass, chargeText };
}

function render() {
  const sequence = cleanSequence(sequenceInput.value);
  const detection = detectSequence(sequence);
  const strandType = document.querySelector('input[name="strandType"]:checked')?.value || "coding";
  lookupResult.innerHTML = "";
  lookupStatus.textContent = "";

  if (detection.type === "empty") {
    currentAnalysis = null;
    emptyState.hidden = false;
    results.hidden = true;
    strandOptions.hidden = true;
    lookupButton.disabled = true;
    sequenceStatus.className = "status-pill";
    sequenceStatus.textContent = "Waiting for sequence";
    return;
  }

  emptyState.hidden = true;
  results.hidden = false;
  strandOptions.hidden = detection.type !== "DNA";

  if (detection.type.startsWith("invalid")) {
    currentAnalysis = null;
    lookupButton.disabled = true;
    sequenceStatus.className = "status-pill invalid";
    sequenceStatus.textContent = "Invalid sequence";
    renderInvalid(sequence, detection);
    return;
  }

  const mrna = transcribe(sequence, detection.type, strandType);
  const translation = translateMrna(mrna);
  const protein = characterizeProtein(translation.chain);

  currentAnalysis = {
    sequence,
    type: detection.type,
    strandType,
    mrna,
    translation,
    protein,
  };

  lookupButton.disabled = translation.proteinSequence.length === 0;
  sequenceStatus.className = "status-pill valid";
  sequenceStatus.textContent = `${detection.type} detected`;

  renderDetection(sequence, detection.type);
  renderTranscription(sequence, detection.type, strandType, mrna);
  renderTranslation(mrna, translation);
  renderAminoAcids(translation);
  renderProtein(translation, protein);
}

function renderInvalid(sequence, detection) {
  document.querySelector("#detectionResult").innerHTML = `
    <div class="callout invalid">
      <strong>This sequence is invalid.</strong>
      <div>Cleaned input: <span class="sequence-box">${escapeHtml(sequence || "No valid letters found")}</span></div>
      <div>Problem found: ${escapeHtml(detection.invalidChars.join(", "))}</div>
    </div>
    <p class="explanation">
      DNA uses A, C, G, and T. RNA uses A, C, G, and U. This input cannot be safely analysed because it contains letters outside those rules, or it mixes T and U in the same sequence.
    </p>
  `;
  document.querySelector("#transcriptionResult").innerHTML = `<p class="callout">Fix the input before transcription can be performed.</p>`;
  document.querySelector("#translationResult").innerHTML = `<p class="callout">Translation is waiting for a valid mRNA sequence.</p>`;
  document.querySelector("#aminoResult").innerHTML = `<p class="callout">No amino-acid chain can be produced from an invalid sequence.</p>`;
  document.querySelector("#proteinResult").innerHTML = `<p class="callout">No protein can be characterised yet.</p>`;
}

function renderDetection(sequence, type) {
  const tCount = (sequence.match(/T/g) || []).length;
  const uCount = (sequence.match(/U/g) || []).length;
  document.querySelector("#detectionResult").innerHTML = `
    <div class="stats-grid">
      <div class="stat"><strong>${type}</strong><span>Sequence type</span></div>
      <div class="stat"><strong>${sequence.length}</strong><span>Nucleotides</span></div>
      <div class="stat"><strong>${tCount}</strong><span>T bases</span></div>
      <div class="stat"><strong>${uCount}</strong><span>U bases</span></div>
    </div>
    <div class="sequence-box">${escapeHtml(sequence)}</div>
    <p class="explanation">
      Detection checks the letters in the sequence. DNA contains thymine, written as T, while RNA contains uracil, written as U. This input only uses valid nucleotide letters and its T/U pattern identifies it as ${type}.
    </p>
  `;
}

function renderTranscription(sequence, type, strandType, mrna) {
  const method = type === "RNA"
    ? "Because the input is already RNA, it is treated as the mRNA used for translation."
    : strandType === "template"
      ? "Because you selected the template strand, each DNA base was paired with its RNA partner: A becomes U, T becomes A, C becomes G, and G becomes C."
      : "Because you selected the coding strand, the sequence already matches the mRNA message except that DNA uses T where RNA uses U, so every T was changed to U.";

  document.querySelector("#transcriptionResult").innerHTML = `
    <h3>Input sequence</h3>
    <div class="sequence-box">${escapeHtml(sequence)}</div>
    <h3>mRNA sequence</h3>
    <div class="sequence-box">${escapeHtml(mrna)}</div>
    <p class="explanation">
      Transcription is the step where a DNA message is converted into messenger RNA. ${method}
    </p>
  `;
}

function renderTranslation(mrna, translation) {
  const codonCards = translation.codons.map((item) => {
    const info = aminoInfo[item.symbol];
    const label = item.isStop ? "Stop signal" : `${info.name} (${info.three}, ${item.symbol})`;
    const tag = item.isStop ? `<span class="tag stop">Stop codon</span>` : item.isStart ? `<span class="tag start">Start codon</span>` : "";
    return `<div class="mini-card"><strong>${item.position}. ${item.codon}</strong><span>${label}</span>${tag}</div>`;
  }).join("");

  const leftoverText = translation.leftover
    ? ` The final ${translation.leftover} base${translation.leftover > 1 ? "s were" : " was"} left over because translation reads only complete groups of three.`
    : "";

  document.querySelector("#translationResult").innerHTML = `
    <div class="sequence-box">${escapeHtml(mrna.match(/.{1,3}/g)?.join(" ") || "")}</div>
    <div class="codon-grid">${codonCards || "<p>No complete codons were found.</p>"}</div>
    <p class="explanation">
      Translation reads mRNA three letters at a time. Each three-letter codon points to one amino acid, while stop codons tell the cell where to end the chain. For this input, protein building starts at the ${translation.startMode}.${leftoverText}
    </p>
  `;
}

function renderAminoAcids(translation) {
  const cards = translation.chain.map((symbol, index) => {
    const info = aminoInfo[symbol];
    return `<div class="mini-card"><strong>${index + 1}. ${info.name}</strong><span>${info.three} / ${symbol}</span><span class="tag">${info.group}</span></div>`;
  }).join("");

  document.querySelector("#aminoResult").innerHTML = `
    <div class="sequence-box">${escapeHtml(translation.chain.join(" - ") || "No amino acids produced")}</div>
    <div class="amino-grid">${cards || "<p>The mRNA did not produce an amino-acid chain.</p>"}</div>
    <p class="explanation">
      Amino acids are small building blocks used to make proteins. The polypeptide chain is the ordered list of amino acids produced from the mRNA codons. In this sequence, the codons create ${translation.chain.length} amino acid${translation.chain.length === 1 ? "" : "s"}.
    </p>
  `;
}

function renderProtein(translation, protein) {
  const frequencyRows = Object.entries(protein.frequency)
    .map(([symbol, count]) => `<div class="mini-card"><strong>${aminoInfo[symbol].name}</strong><span>${symbol}: ${count}</span></div>`)
    .join("");

  document.querySelector("#proteinResult").innerHTML = `
    <h3>Protein sequence</h3>
    <div class="sequence-box">${escapeHtml(translation.proteinSequence || "No protein sequence produced")}</div>
    <div class="stats-grid">
      <div class="stat"><strong>${translation.chain.length}</strong><span>Amino acids</span></div>
      <div class="stat"><strong>${protein.mass.toFixed(1)}</strong><span>Approx. Daltons</span></div>
      <div class="stat"><strong>${protein.counts.hydrophobic}</strong><span>Hydrophobic residues</span></div>
      <div class="stat"><strong>${protein.chargeText}</strong><span>Charge tendency</span></div>
    </div>
    <div class="amino-grid">${frequencyRows || "<p>No composition to display.</p>"}</div>
    <p class="explanation">
      A protein is the folded, working form that can arise from a polypeptide chain. This characterisation counts the amino-acid types, estimates the molecular mass, and gives a simple property summary. The database lookup compares this sequence with known proteins so a real-world match can show the protein name, organism, and known function.
    </p>
  `;
}

async function readFile(file) {
  const text = await file.text();
  sequenceInput.value = text;
  render();
}

async function searchUniProt() {
  if (!currentAnalysis?.translation.proteinSequence) return;

  const sequence = currentAnalysis.translation.proteinSequence;
  lookupButton.disabled = true;
  lookupStatus.textContent = "Searching UniProt...";
  lookupResult.innerHTML = "";

  try {
    const matches = await runUniProtPeptideSearch(sequence);
    renderLookup(matches, sequence);
  } catch (error) {
    const searchUrl = `https://www.uniprot.org/uniprotkb?query=${encodeURIComponent(sequence)}`;
    lookupResult.innerHTML = `
      <p class="callout">
        The live UniProt request could not complete in this browser. You can still search the protein sequence directly:
        <a href="${searchUrl}" target="_blank" rel="noreferrer">Open UniProt search</a>.
      </p>
    `;
    lookupStatus.textContent = "Lookup blocked or unavailable.";
  } finally {
    lookupButton.disabled = false;
  }
}

async function runUniProtPeptideSearch(sequence) {
  const form = new FormData();
  form.append("peps", sequence);
  form.append("lEQi", "100");
  form.append("eCut", "1");

  const submit = await fetch("https://rest.uniprot.org/peptidesearch", {
    method: "POST",
    body: form,
  });

  if (!submit.ok) throw new Error("UniProt peptide search failed");
  const location = submit.headers.get("location");
  if (!location) throw new Error("UniProt did not return a job location");

  let job = null;
  for (let attempt = 0; attempt < 8; attempt += 1) {
    const response = await fetch(location);
    if (!response.ok) throw new Error("Unable to poll UniProt peptide job");
    job = await response.json();
    if (job.results || job.matches) break;
    await new Promise((resolve) => setTimeout(resolve, 1200));
  }

  const rawMatches = job?.results || job?.matches || [];
  const accessions = rawMatches
    .map((item) => item?.primaryAccession || item?.accession || item?.uniProtKBAccession || item?.entry?.primaryAccession)
    .filter(Boolean)
    .slice(0, 6);

  if (accessions.length === 0) return [];

  const query = accessions.map((accession) => `accession:${accession}`).join(" OR ");
  const detailsResponse = await fetch(`https://rest.uniprot.org/uniprotkb/search?query=${encodeURIComponent(query)}&fields=accession,protein_name,organism_name,cc_function&format=json&size=6`);
  if (!detailsResponse.ok) throw new Error("Unable to load UniProt match details");
  const details = await detailsResponse.json();
  return details.results || [];
}

function renderLookup(matches, sequence) {
  if (!matches.length) {
    lookupStatus.textContent = "No strong matches found.";
    lookupResult.innerHTML = `
      <p class="callout">
        UniProt did not return a confident match for this exact protein sequence. Short classroom examples often have no unique real-world match because many proteins share small fragments.
      </p>
    `;
    return;
  }

  lookupStatus.textContent = `${matches.length} match${matches.length === 1 ? "" : "es"} found.`;
  const cards = matches.map((entry) => {
    const accession = entry.primaryAccession || "Unknown accession";
    const proteinName = entry.proteinDescription?.recommendedName?.fullName?.value
      || entry.proteinDescription?.submissionNames?.[0]?.fullName?.value
      || "Protein name not supplied";
    const organism = entry.organism?.scientificName || "Organism not supplied";
    const functionComment = entry.comments?.find((comment) => comment.commentType === "FUNCTION");
    const functionText = functionComment?.texts?.[0]?.value || "Function not described in the returned record.";
    return `
      <div class="mini-card">
        <strong>${escapeHtml(proteinName)}</strong>
        <p>${escapeHtml(organism)}</p>
        <p>${escapeHtml(functionText)}</p>
        <a href="https://www.uniprot.org/uniprotkb/${encodeURIComponent(accession)}" target="_blank" rel="noreferrer">${escapeHtml(accession)}</a>
      </div>
    `;
  }).join("");

  lookupResult.innerHTML = `
    <div class="lookup-grid">${cards}</div>
    <p class="explanation">
      These UniProt results are known protein records related to the sequence ${escapeHtml(sequence)}. A match suggests that the classroom sequence may correspond to part or all of a real protein found in the listed organism.
    </p>
  `;
}

sequenceInput.addEventListener("input", render);
fileInput.addEventListener("change", (event) => {
  const [file] = event.target.files;
  if (file) readFile(file);
});

dropZone.addEventListener("dragover", (event) => {
  event.preventDefault();
  dropZone.classList.add("dragging");
});

dropZone.addEventListener("dragleave", () => {
  dropZone.classList.remove("dragging");
});

dropZone.addEventListener("drop", (event) => {
  event.preventDefault();
  dropZone.classList.remove("dragging");
  const [file] = event.dataTransfer.files;
  if (file) readFile(file);
});

document.querySelectorAll('input[name="strandType"]').forEach((input) => {
  input.addEventListener("change", render);
});

document.querySelector("#sampleDna").addEventListener("click", () => {
  sequenceInput.value = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG";
  render();
});

document.querySelector("#sampleRna").addEventListener("click", () => {
  sequenceInput.value = "AUGGCCAUUGUAAUGGGCCGCUGAAAGGGUGCCCGAUAG";
  render();
});

document.querySelector("#clearInput").addEventListener("click", () => {
  sequenceInput.value = "";
  render();
  sequenceInput.focus();
});

lookupButton.addEventListener("click", searchUniProt);
lookupButton.disabled = true;
render();
