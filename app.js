// ── Globals ──────────────────────────────────────────────────────
let RDKitModule = null;
let viewer3D = null;
let isSpinning = false;

// Compiled RDKit Query Molecules (cached for performance)
let compiledAlerts = [];
let compiledPains = [];

const $  = (sel) => document.querySelector(sel);
const $$ = (sel) => document.querySelectorAll(sel);

// UI Elements
const elOverlay   = $('#loading-overlay');
const elInput     = $('#smiles-input');
const elBtn       = $('#analyze-btn');
const elError     = $('#error-msg');
const elResults   = $('#results');
const elMolCont   = $('#molecule-container');
const el3DContainer = $('#molecule-3d-container');
const elLoading3D = $('#loading-3d');
const elSpinBtn   = $('#spin-btn');
const elTableBody = $('#properties-table tbody');
const elQedValue  = $('#qed-value');
const elQedLevel  = $('#qed-level');

// Rule badges and details containers
const elBadgeLipinski = $('#badge-lipinski');
const elSummaryLipinski = $('#lipinski-summary');
const elDetailsLipinski = $('#lipinski-details');

const elBadgeVeber = $('#badge-veber');
const elSummaryVeber = $('#veber-summary');
const elDetailsVeber = $('#veber-details');

const elBadgeEgan = $('#badge-egan');
const elSummaryEgan = $('#egan-summary');
const elDetailsEgan = $('#egan-details');

const elBadgeBbb = $('#badge-bbb');
const elSummaryBbb = $('#bbb-summary');
const elDetailsBbb = $('#bbb-details');

const elBadgePains = $('#badge-pains');
const elSummaryPains = $('#pains-summary');
const elPainsList = $('#pains-list');

// Verdict and Medical Applications
const elClinicalBox = $('#clinical-verdict-box');
const elVerdictBadge = $('#verdict-badge');
const elVerdictText = $('#verdict-text');
const elAppRoute = $('#app-route-text');
const elAppTarget = $('#app-target-text');
const elAppOpt = $('#app-optimization-text');

// ── QED Desirability Math & Constants ─────────────────────────────────────
const QED_PARAMS = {
    'MW':     { A: 2.817065973, B: 392.5754953, C: 290.7489764, D: 2.419764353, E: 49.22325677, F: 65.37051707, DMAX: 104.9805561 },
    'ALOGP':  { A: 3.172690585, B: 137.8624751, C: 2.534937431, D: 4.581497897, E: 0.822739154, F: 0.576295591, DMAX: 131.3186604 },
    'HBA':    { A: 2.948620388, B: 160.4605972, C: 3.615294657, D: 4.435986202, E: 0.290141953, F: 1.300669958, DMAX: 148.7763046 },
    'HBD':    { A: 1.618662227, B: 1010.051101, C: 0.985094388, D: 0.000000001, E: 0.713820843, F: 0.920922555, DMAX: 258.1632616 },
    'PSA':    { A: 1.876861559, B: 125.2232657, C: 62.90773554, D: 87.83366614, E: 12.01999824, F: 28.51324732, DMAX: 104.5686167 },
    'ROTB':   { A: 0.010000000, B: 272.4121427, C: 2.558379970, D: 1.565547684, E: 1.271567166, F: 2.758063707, DMAX: 105.4420403 },
    'AROM':   { A: 3.217788970, B: 957.7374108, C: 2.274627939, D: 0.000000001, E: 1.317690384, F: 0.375760881, DMAX: 312.3372610 },
    'ALERTS': { A: 0.010000000, B: 1199.094025, C: -0.09002883, D: 0.000000001, E: 0.185904477, F: 0.875193782, DMAX: 417.7253140 }
};

const QED_WEIGHTS = {
    MW: 0.66,
    ALOGP: 0.46,
    HBA: 0.05,
    HBD: 0.61,
    PSA: 0.06,
    ROTB: 0.65,
    AROM: 0.48,
    ALERTS: 0.95
};

// Asymmetric Double Sigmoidal (ADS) desirability function
function ads(x, p) {
    let exp1 = 1 + Math.exp(-1 * (x - p.C + p.D / 2) / p.E);
    let exp2 = 1 + Math.exp(-1 * (x - p.C - p.D / 2) / p.F);
    let dx = p.A + p.B / exp1 * (1 - 1 / exp2);
    return dx / p.DMAX;
}

// QED score calculation
function calculateQED(properties) {
    let sumW = 0;
    let sumWlnD = 0;
    for (let key in QED_PARAMS) {
        let x = properties[key];
        let p = QED_PARAMS[key];
        let w = QED_WEIGHTS[key];
        let d = ads(x, p);
        if (d < 1e-10) d = 1e-10; // Cap to avoid ln(0)
        sumW += w;
        sumWlnD += w * Math.log(d);
    }
    return Math.exp(sumWlnD / sumW);
}

// ── Init RDKit & Precompile Queries ──────────────────────────────────────────
initRDKitModule().then(function (instance) {
    RDKitModule = instance;
    
    // Set loading message for query compilation
    elOverlay.querySelector('p').textContent = 'Đang biên dịch bộ lọc cấu trúc (QED & PAINS)...';
    
    setTimeout(() => {
        compileQueries();
        elOverlay.classList.add('hidden');
        elBtn.disabled = false;
        elInput.focus();
    }, 100);
}).catch(function (err) {
    elOverlay.querySelector('p').innerHTML = '❌ Không tải được RDKit.js. Vui lòng tải lại trang hoặc kiểm tra kết nối mạng.';
    console.error(err);
});

function compileQueries() {
    console.time("Compile Queries");
    
    // 1. QED Alerts SMARTS Compilation
    compiledAlerts = QED_ALERTS_DATA.map((smarts, idx) => {
        let qmol = RDKitModule.get_qmol(smarts);
        if (!qmol) console.warn(`Failed to compile QED alert SMARTS at index ${idx}: ${smarts}`);
        return qmol;
    }).filter(m => m !== null);
    
    // 2. PAINS Filters SMARTS Compilation
    compiledPains = PAINS_DATA.map((item, idx) => {
        let qmol = RDKitModule.get_qmol(item.smarts);
        if (!qmol) {
            return null;
        }
        return {
            qmol: qmol,
            name: item.name,
            smarts: item.smarts
        };
    }).filter(item => item !== null);
    
    console.timeEnd("Compile Queries");
    console.log(`Precompiled: ${compiledAlerts.length} QED Alerts, ${compiledPains.length} PAINS Filters.`);
}

// ── Events ──────────────────────────────────────────────────────
elBtn.addEventListener('click', analyze);
elInput.addEventListener('keydown', function (e) { if (e.key === 'Enter') analyze(); });

$$('.chip').forEach(function (chip) {
    chip.addEventListener('click', function () {
        elInput.value = chip.dataset.smiles;
        analyze();
    });
});

// Spin Control Event
elSpinBtn.addEventListener('click', function () {
    isSpinning = !isSpinning;
    if (isSpinning) {
        elSpinBtn.classList.add('active');
        elSpinBtn.textContent = 'Dừng xoay';
        if (viewer3D) viewer3D.spin(true);
    } else {
        elSpinBtn.classList.remove('active');
        elSpinBtn.textContent = 'Tự động xoay';
        if (viewer3D) viewer3D.spin(false);
    }
});

// ── Main Analysis Execution ──────────────────────────────────────
async function analyze() {
    let smiles = elInput.value.trim();
    if (!smiles) return;

    // Reset UI
    elError.classList.add('hidden');
    elResults.classList.add('hidden');

    // Parse molecule via RDKit
    let mol = RDKitModule.get_mol(smiles);
    if (!mol || !mol.is_valid()) {
        showError('❌ Chuỗi SMILES không hợp lệ. Vui lòng kiểm tra lại cấu trúc hóa học của chất.');
        if (mol) mol.delete();
        return;
    }

    // Normalized SMILES to display
    let normalizedSmiles = mol.get_smiles();

    // 1. Draw 2D Vector Structure
    drawMolecule2D(mol);

    // 2. Fetch and Draw 3D Conformation
    // Running async without blocking the rest of chemical calculation
    fetch3DStructure(normalizedSmiles);

    // 3. Compute Properties & Rules
    let desc = JSON.parse(mol.get_descriptors());
    
    // Count QED Structural Alerts
    let alertsCount = 0;
    compiledAlerts.forEach(qmol => {
        let match = mol.get_substruct_match(qmol);
        if (match && match !== '{}') {
            alertsCount++;
        }
    });

    // Match PAINS Filters
    let painsHits = [];
    compiledPains.forEach(item => {
        let match = mol.get_substruct_match(item.qmol);
        if (match && match !== '{}') {
            painsHits.push({ name: item.name, smarts: item.smarts });
        }
    });

    // Populate Physicochemical Properties Object
    let props = {
        MW: desc.exactmw || desc.amw || 0,
        ALOGP: desc.CrippenClogP || 0,
        HBA: desc.NumHBA || 0,
        HBD: desc.NumHBD || 0,
        PSA: desc.tpsa || 0,
        ROTB: desc.NumRotatableBonds || 0,
        AROM: desc.NumAromaticRings || 0,
        ALERTS: alertsCount
    };

    // Render Physicochemical table
    renderPhysTable(normalizedSmiles, desc, alertsCount);

    // Calculate & Display QED
    let qedScore = calculateQED(props);
    updateQedRadial(qedScore);

    // Check Rules
    let lipinski = checkLipinski(props);
    let veber = checkVeber(props);
    let egan = checkEgan(props);
    let bbb = checkBBB(props);
    displayPAINS(painsHits);

    // Generate clinical biomedical conclusion and applications
    generateConclusion(props, lipinski, veber, egan, painsHits, bbb, qedScore);

    // Show Results with Anim
    elResults.classList.remove('hidden');
    elResults.scrollIntoView({ behavior: 'smooth', block: 'start' });

    mol.delete();
}

// ── Draw 2D structure ─────────────────────────────────────────────
function drawMolecule2D(mol) {
    let opts = JSON.stringify({
        width: 500,
        height: 300,
        addStereoAnnotation: true,
        backgroundColour: [0, 0, 0, 0],
        bondLineWidth: 2.0,
        padding: 0.1,
        annotationFontScale: 0.7,
        legendFontSize: 14
    });
    let svg = mol.get_svg_with_highlights(opts);
    elMolCont.innerHTML = svg;
}

// ── Fetch and Render 3D Conformation ──────────────────────────────
async function fetch3DStructure(smiles) {
    elLoading3D.classList.remove('hidden');
    el3DContainer.innerHTML = '';
    
    let sdf = null;
    
    // Method 1: PubChem PUG REST
    try {
        let pubchemUrl = `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/${encodeURIComponent(smiles)}/SDF?record_type=3d`;
        let response = await fetch(pubchemUrl);
        if (response.ok) {
            sdf = await response.text();
            console.log("3D conformation retrieved from PubChem");
        }
    } catch (e) {
        console.warn("PubChem 3D retrieval failed:", e);
    }
    
    // Method 2: NIH Cactus (fallback / on-the-fly 3D generator)
    if (!sdf) {
        try {
            let cactusUrl = `https://cactus.nci.nih.gov/chemical/structure/${encodeURIComponent(smiles)}/file?format=sdf&get3d=true`;
            let response = await fetch(cactusUrl);
            if (response.ok) {
                sdf = await response.text();
                console.log("3D conformation generated by Cactus NCI");
            }
        } catch (e) {
            console.warn("Cactus NCI 3D generation failed:", e);
        }
    }
    
    elLoading3D.classList.add('hidden');
    
    if (sdf && sdf.trim().length > 0) {
        render3D(sdf);
    } else {
        el3DContainer.innerHTML = `
            <div style="display:flex; flex-direction:column; align-items:center; justify-content:center; height:100%; padding:20px; text-align:center; color:var(--text-secondary);">
                <span style="font-size:28px; margin-bottom:10px;">⚠️</span>
                <p style="font-size:13px; font-weight:500;">Không đồng bộ được tọa độ 3D động.</p>
                <p style="font-size:11px; color:var(--text-dim); margin-top:4px;">Chất này có thể là cấu trúc quá mới hoặc vượt ngoài phạm vi giải quyết của các API trực tuyến công cộng.</p>
            </div>`;
    }
}

function render3D(sdfData) {
    try {
        el3DContainer.innerHTML = '';
        viewer3D = $3Dmol.createViewer(el3DContainer, {
            backgroundColor: 'transparent',
            id: 'mol-canvas-3d'
        });
        
        viewer3D.addModel(sdfData, "sdf");
        
        // Custom premium visualization style
        viewer3D.setStyle({}, {
            stick: { colorscheme: 'Jmol', radius: 0.16 },
            sphere: { colorscheme: 'Jmol', scale: 0.23 }
        });
        
        viewer3D.zoomTo();
        viewer3D.render();
        
        // Spin if active
        if (isSpinning) {
            viewer3D.spin(true);
        }
    } catch (err) {
        console.error("WebGL rendering error:", err);
        el3DContainer.innerHTML = '<div style="padding:20px; color:var(--accent-rose); font-size:13px; text-align:center;">Lỗi dựng hình 3D WebGL.</div>';
    }
}

// ── Populate Physicochemical Table ───────────────────────────────
function renderPhysTable(smiles, desc, alertsCount) {
    let rows = [
        ['Công thức phân tử (Formula)', desc.MolFormula || '—', 'Vật lý'],
        ['Khối lượng phân tử (MW)', round(desc.exactmw || desc.amw, 3) + ' Da', desc.exactmw <= 500 ? 'Phù hợp' : 'Quá lớn (>500)'],
        ['Hệ số phân bố LogP', round(desc.CrippenClogP, 3), desc.CrippenClogP <= 5 ? 'Phù hợp' : 'Kị nước cao (>5)'],
        ['Nhóm cho H-Bond (HBD)', desc.NumHBD ?? 0, desc.NumHBD <= 5 ? 'Phù hợp' : 'Vượt ngưỡng (>5)'],
        ['Nhóm nhận H-Bond (HBA)', desc.NumHBA ?? 0, desc.NumHBA <= 10 ? 'Phù hợp' : 'Vượt ngưỡng (>10)'],
        ['Diện tích bề mặt cực (TPSA)', round(desc.tpsa, 3) + ' Å²', desc.tpsa <= 140 ? 'Độ thấm tốt' : 'Thấm kém (>140)'],
        ['Liên kết xoay (RotB)', desc.NumRotatableBonds ?? 0, desc.NumRotatableBonds <= 10 ? 'Linh động tốt' : 'Quá linh động (>10)'],
        ['Số vòng thơm (Aromatic Rings)', desc.NumAromaticRings ?? 0, 'Tính thơm'],
        ['Cảnh báo cấu trúc (Alerts)', alertsCount, alertsCount === 0 ? 'Tốt' : alertsCount + ' cấu trúc lạ']
    ];

    elTableBody.innerHTML = '';
    rows.forEach(function (r) {
        let tr = document.createElement('tr');
        let statusClass = '';
        if (r[1] === 'Phù hợp' || r[1] === 'Tốt' || r[1] === 'Độ thấm tốt' || r[1] === 'Linh động tốt') {
            statusClass = 'style="color: var(--accent-emerald); font-weight: 500;"';
        } else if (typeof r[2] === 'string' && (r[2].includes('Vượt') || r[2].includes('Quá') || r[2].includes('Kém') || r[2].includes('cấu trúc'))) {
            statusClass = 'style="color: var(--accent-rose); font-weight: 500;"';
        } else {
            statusClass = 'style="color: var(--text-secondary);"';
        }
        
        tr.innerHTML = `<td>${r[0]}</td><td>${r[1]}</td><td ${statusClass}>${r[2]}</td>`;
        elTableBody.appendChild(tr);
    });
}

// ── Update QED radial gauge ──────────────────────────────────────
function updateQedRadial(qed) {
    elQedValue.textContent = qed.toFixed(3);
    
    // Circular SVG math: 2 * Math.PI * 54 = 339.292
    let strokeLen = 339.292;
    let offset = strokeLen - (qed * strokeLen);
    
    let circle = $('.radial-bar');
    circle.style.strokeDashoffset = offset;
    
    // Set level based on QED score
    if (qed >= 0.67) {
        elQedLevel.textContent = "Tốt (Drug-like)";
        elQedLevel.className = "qed-level";
        elQedLevel.style.color = "var(--accent-emerald)";
        circle.style.stroke = "var(--accent-emerald)";
    } else if (qed >= 0.49) {
        elQedLevel.textContent = "Trung bình";
        elQedLevel.style.color = "var(--accent-amber)";
        circle.style.stroke = "var(--accent-amber)";
    } else {
        elQedLevel.textContent = "Kém (Poor)";
        elQedLevel.style.color = "var(--accent-rose)";
        circle.style.stroke = "var(--accent-rose)";
    }
}

// ── Check Lipinski ──────────────────────────────────────────────
function checkLipinski(p) {
    let violations = 0;
    let details = [];

    // MW Check
    if (p.MW > 500) {
        violations++;
        details.push(`<li class="fail-prop"><span>Khối lượng phân tử (MW):</span> <span>${p.MW.toFixed(1)} Da > 500 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>Khối lượng phân tử (MW):</span> <span>${p.MW.toFixed(1)} Da &lt; 500 (✔)</span></li>`);
    }

    // LogP Check
    if (p.ALOGP > 5) {
        violations++;
        details.push(`<li class="fail-prop"><span>Hệ số phân bố (LogP):</span> <span>${p.ALOGP.toFixed(2)} > 5 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>Hệ số phân bố (LogP):</span> <span>${p.ALOGP.toFixed(2)} &lt; 5 (✔)</span></li>`);
    }

    // HBD Check
    if (p.HBD > 5) {
        violations++;
        details.push(`<li class="fail-prop"><span>H-Bond Donors (HBD):</span> <span>${p.HBD} > 5 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>H-Bond Donors (HBD):</span> <span>${p.HBD} &lt;= 5 (✔)</span></li>`);
    }

    // HBA Check
    if (p.HBA > 10) {
        violations++;
        details.push(`<li class="fail-prop"><span>H-Bond Acceptors (HBA):</span> <span>${p.HBA} > 10 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>H-Bond Acceptors (HBA):</span> <span>${p.HBA} &lt;= 10 (✔)</span></li>`);
    }

    let isPass = violations <= 1;
    
    // Set Badge & Layout
    elBadgeLipinski.className = 'rule-badge ' + (isPass ? 'badge-pass' : 'badge-fail');
    elBadgeLipinski.textContent = isPass ? 'Đạt' : 'Vi phạm';
    elSummaryLipinski.innerHTML = isPass 
        ? `<strong>Đạt quy tắc Lipinski.</strong> Phân tử có khả dụng sinh học tốt qua đường uống (oral availability). Vi phạm: ${violations}/4.`
        : `<strong>Không đạt quy tắc Lipinski.</strong> Phân tử có thể hấp thu kém khi dùng đường uống. Vi phạm: ${violations}/4.`;
    
    elDetailsLipinski.innerHTML = details.join('');
    return { isPass: isPass, violations: violations };
}

// ── Check Veber ─────────────────────────────────────────────────
function checkVeber(p) {
    let violations = 0;
    let details = [];

    // Rotatable Bonds check
    if (p.ROTB > 10) {
        violations++;
        details.push(`<li class="fail-prop"><span>Liên kết xoay (RotB):</span> <span>${p.ROTB} > 10 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>Liên kết xoay (RotB):</span> <span>${p.ROTB} &lt;= 10 (✔)</span></li>`);
    }

    // TPSA check
    if (p.PSA > 140) {
        violations++;
        details.push(`<li class="fail-prop"><span>Diện tích bề mặt cực (TPSA):</span> <span>${p.PSA.toFixed(1)} Å² > 140 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>Diện tích bề mặt cực (TPSA):</span> <span>${p.PSA.toFixed(1)} Å² &lt;= 140 (✔)</span></li>`);
    }

    let isPass = violations === 0;

    elBadgeVeber.className = 'rule-badge ' + (isPass ? 'badge-pass' : 'badge-fail');
    elBadgeVeber.textContent = isPass ? 'Đạt' : 'Vi phạm';
    elSummaryVeber.innerHTML = isPass
        ? `<strong>Đạt quy tắc Veber.</strong> Phân tử có độ linh hoạt tốt và diện tích bề mặt phân cực lý tưởng, thuận lợi cho việc đi qua thành ruột.`
        : `<strong>Vi phạm tiêu chuẩn Veber.</strong> Liên kết quá linh động hoặc diện tích phân cực quá lớn làm giảm hấp thu màng ruột.`;

    elDetailsVeber.innerHTML = details.join('');
    return { isPass: isPass, violations: violations };
}

// ── Check Egan ──────────────────────────────────────────────────
function checkEgan(p) {
    let violations = 0;
    let details = [];

    // LogP check
    if (p.ALOGP < -1.0 || p.ALOGP > 5.8) {
        violations++;
        details.push(`<li class="fail-prop"><span>LogP (${p.ALOGP.toFixed(2)}):</span> <span>Ngoài khoảng [-1.0, 5.8] (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>LogP (${p.ALOGP.toFixed(2)}):</span> <span>Trong khoảng [-1.0, 5.8] (✔)</span></li>`);
    }

    // TPSA check
    if (p.PSA > 132) {
        violations++;
        details.push(`<li class="fail-prop"><span>TPSA (${p.PSA.toFixed(1)} Å²):</span> <span>Vượt mức 132 (✖)</span></li>`);
    } else {
        details.push(`<li class="pass-prop"><span>TPSA (${p.PSA.toFixed(1)} Å²):</span> <span>Dưới mức 132 (✔)</span></li>`);
    }

    let isPass = violations === 0;

    elBadgeEgan.className = 'rule-badge ' + (isPass ? 'badge-pass' : 'badge-fail');
    elBadgeEgan.textContent = isPass ? 'Đạt' : 'Vi phạm';
    elSummaryEgan.innerHTML = isPass
        ? `<strong>Đạt quy tắc Egan.</strong> Đặc tính lý hóa tối ưu cho việc hấp thu và vận chuyển thụ động qua các màng sinh học.`
        : `<strong>Không đạt quy tắc Egan.</strong> Gặp khó khăn trong quá trình khuếch tán thụ động qua tế bào biểu mô màng ruột.`;

    elDetailsEgan.innerHTML = details.join('');
    return { isPass: isPass, violations: violations };
}

// ── Check BBB Permeability ──────────────────────────────────────
function checkBBB(p) {
    let details = [];
    let bbbScore = 0;

    // MW <= 400
    if (p.MW <= 400) { bbbScore++; details.push(`<li class="pass-prop"><span>Khối lượng (MW) &lt; 400 Da:</span> <span>${p.MW.toFixed(1)} Da (✔)</span></li>`); }
    else { details.push(`<li class="fail-prop"><span>Khối lượng (MW) &gt; 400 Da:</span> <span>${p.MW.toFixed(1)} Da (✖)</span></li>`); }

    // LogP [1.5, 5.0]
    if (p.ALOGP >= 1.5 && p.ALOGP <= 5.0) { bbbScore++; details.push(`<li class="pass-prop"><span>LogP trong khoảng [1.5, 5.0]:</span> <span>${p.ALOGP.toFixed(2)} (✔)</span></li>`); }
    else { details.push(`<li class="fail-prop"><span>LogP ngoài khoảng [1.5, 5.0]:</span> <span>${p.ALOGP.toFixed(2)} (✖)</span></li>`); }

    // TPSA < 90
    if (p.PSA < 90) { bbbScore++; details.push(`<li class="pass-prop"><span>TPSA &lt; 90 Å²:</span> <span>${p.PSA.toFixed(1)} Å² (✔)</span></li>`); }
    else { details.push(`<li class="fail-prop"><span>TPSA &gt; 90 Å²:</span> <span>${p.PSA.toFixed(1)} Å² (✖)</span></li>`); }

    // HBD <= 2
    if (p.HBD <= 2) { bbbScore++; details.push(`<li class="pass-prop"><span>Nhóm cho HBD &lt;= 2:</span> <span>${p.HBD} (✔)</span></li>`); }
    else { details.push(`<li class="fail-prop"><span>Nhóm cho HBD &gt; 2:</span> <span>${p.HBD} (✖)</span></li>`); }

    // HBA <= 5
    if (p.HBA <= 5) { bbbScore++; details.push(`<li class="pass-prop"><span>Nhóm nhận HBA &lt;= 5:</span> <span>${p.HBA} (✔)</span></li>`); }
    else { details.push(`<li class="fail-prop"><span>Nhóm nhận HBA &gt; 5:</span> <span>${p.HBA} (✖)</span></li>`); }

    // RotB <= 8
    if (p.ROTB <= 8) { bbbScore++; details.push(`<li class="pass-prop"><span>Liên kết xoay &lt;= 8:</span> <span>${p.ROTB} (✔)</span></li>`); }
    else { details.push(`<li class="fail-prop"><span>Liên kết xoay &gt; 8:</span> <span>${p.ROTB} (✖)</span></li>`); }

    let status = "";
    let badgeClass = "";
    if (bbbScore >= 5) {
        status = "Thấm tốt (BBB+)";
        badgeClass = "badge-pass";
        elSummaryBbb.innerHTML = `<strong>Khả năng đi qua hàng rào máu não cao.</strong> Phân tử đáp ứng hầu hết tiêu chí (${bbbScore}/6) để vượt qua màng lipid của mạch máu não bằng khuếch tán thụ động. Phù hợp cho đích CNS.`;
    } else if (bbbScore >= 3) {
        status = "Thấm TB";
        badgeClass = "badge-warn";
        elSummaryBbb.innerHTML = `<strong>Khả năng thấm trung bình hoặc có điều kiện.</strong> Đáp ứng ${bbbScore}/6 chỉ số. Hợp chất có thể cần liều cao hơn hoặc cơ chế vận chuyển chủ động để vào hệ thần kinh trung ương.`;
    } else {
        status = "Thấm kém (BBB-)";
        badgeClass = "badge-fail";
        elSummaryBbb.innerHTML = `<strong>Hàng rào máu não giữ lại ngoại vi.</strong> Chỉ số lý hóa (${bbbScore}/6) nghiêng về tính phân cực cao hoặc kích thước cồng kềnh, phân tử khó vượt qua mạch máu não. Tối ưu cho đích ngoại vi để tránh tác dụng phụ CNS.`;
    }

    elBadgeBbb.className = 'rule-badge ' + badgeClass;
    elBadgeBbb.textContent = status;
    elDetailsBbb.innerHTML = details.join('');

    return status;
}

// ── Display PAINS ───────────────────────────────────────────────
function displayPAINS(hits) {
    if (hits.length === 0) {
        elBadgePains.className = 'rule-badge badge-pass';
        elBadgePains.textContent = 'SẠCH (Clear)';
        elSummaryPains.innerHTML = `<strong>Không phát hiện cấu trúc nhiễu.</strong> Phân tử vượt qua bộ lọc PAINS thành công, chứng tỏ có hoạt tính sinh học đặc hiệu thực sự và không gây phản ứng giả trong thử nghiệm sàng lọc.`;
        elPainsList.innerHTML = `<p class="pains-clear">✔ Phân tử an toàn, không chứa nhóm chức phản ứng không chọn lọc.</p>`;
    } else {
        elBadgePains.className = 'rule-badge badge-fail';
        elBadgePains.textContent = 'CẢNH BÁO';
        elSummaryPains.innerHTML = `<strong>Phát hiện cảnh báo nhiễu PAINS.</strong> Phân tử chứa ${hits.length} nhóm cấu trúc có hoạt tính phi đặc hiệu. Hợp chất có nguy cơ cao tạo kết quả dương tính giả trong các thử nghiệm hoạt tính sinh học.`;
        
        let listHtml = '';
        hits.forEach(hit => {
            listHtml += `<div class="pains-item"><span>Cảnh báo: ${hit.name}</span><span>SMARTS: ${hit.smarts}</span></div>`;
        });
        elPainsList.innerHTML = listHtml;
    }
}

// ── Auto Conclusion Generator ────────────────────────────────────
function generateConclusion(p, lipinski, veber, egan, pains, bbb, qed) {
    let generalVerdict = "";
    let generalClass = "";
    
    // Overall suitability algorithm
    let ruleFails = (lipinski.isPass ? 0 : 1) + (veber.isPass ? 0 : 1) + (egan.isPass ? 0 : 1);
    
    if (qed >= 0.67 && ruleFails <= 1 && pains.length === 0) {
        generalVerdict = "ỨNG VIÊN TIỀM NĂNG CAO";
        generalClass = "verdict-good";
        elVerdictText.textContent = `Hợp chất thể hiện một hồ sơ hóa tin học xuất sắc để làm thuốc với điểm QED đạt mức tối ưu (${qed.toFixed(2)}) và tuân thủ chặt chẽ các quy tắc hấp thu Lipinski, Veber, Egan. Cấu trúc hóa học hoàn toàn sạch khỏi các tác nhân gây nhiễu PAINS. Điều này cho thấy đây là một cấu trúc dẫn đường (lead compound) rất đáng tin cậy để triển khai các nghiên cứu đích sinh học chuyên sâu.`;
    } else if (qed >= 0.49 && ruleFails <= 2 && pains.length === 0) {
        generalVerdict = "CÓ THỂ LÀM THUỐC (CẦN TỐI ƯU)";
        generalClass = "verdict-warn";
        elVerdictText.textContent = `Hợp chất có đặc tính hóa lý trung bình (QED = ${qed.toFixed(2)}) và vi phạm một vài tiêu chuẩn hấp thu nhẹ. Không chứa các nhóm phản ứng gây nhiễu PAINS, điều này giữ cho hoạt tính sinh học của hợp chất có tính đặc hiệu. Cần tiến hành tối ưu hóa hóa học (lead optimization) để tinh chỉnh độ tan (LogP) hoặc độ cồng kềnh (MW) nhằm nâng cao hoạt tính lý học và khả năng hấp thu.`;
    } else {
        generalVerdict = "TIỀM NĂNG KÉM / CẦN CẢI TỔ LỚN";
        generalClass = "verdict-poor";
        
        let reason = "";
        if (pains.length > 0) {
            reason = "do chứa nhóm chức phản ứng không chọn lọc (cảnh báo PAINS) dễ tạo dương tính giả hoặc gây độc tính.";
        } else {
            reason = "do vi phạm nhiều quy tắc lý hóa cơ bản (Lipinski, Veber, Egan), khiến khả năng hòa tan và hấp thu sinh học kém.";
        }
        
        elVerdictText.textContent = `Hợp chất hiện tại có tiềm năng làm thuốc rất thấp (QED = ${qed.toFixed(2)}) ${reason} Khuyên dùng: Xem xét thay đổi khung phân tử cơ bản (scaffold hopping) hoặc thực hiện loại bỏ/thay thế các nhóm phản ứng kém bền, phân cực mạnh để chuyển đổi cấu trúc phân tử thành dạng dung nạp dược học tốt hơn.`;
    }

    elClinicalBox.className = "conclusion-box " + generalClass;
    elVerdictBadge.textContent = generalVerdict;

    // 1. Optimum route
    if (lipinski.isPass && veber.isPass && egan.isPass) {
        elAppRoute.textContent = "Đường uống (Oral Route). Đặc tính dung tan tốt (LogP lý tưởng), diện tích bề mặt cực (TPSA <= 132) và số liên kết xoay hạn chế giúp phân tử dễ khuếch tán thụ động qua biểu mô ruột non, hấp thu cao vào tuần hoàn chung.";
    } else if (p.PSA > 140 || p.MW > 550) {
        elAppRoute.textContent = "Đường tiêm (Intravenous/Parental) hoặc Hệ dẫn thuốc nano. Phân tử có kích thước lớn hoặc phân cực rất mạnh (TPSA lớn) khiến nó không thể thẩm thấu hiệu quả qua ruột. Các dạng bào chế nâng cao sẽ giúp bỏ qua rào cản hấp thu.";
    } else {
        elAppRoute.textContent = "Đường uống hạn chế / Cần tiền chất (Prodrug). Sự hấp thu qua đường tiêu hóa không hoàn toàn do vi phạm tính lý hóa. Việc thiết kế tiền chất este hóa hoặc công thức hòa tan đặc biệt là cần thiết.";
    }

    // 2. Target Scope (CNS vs Peripheral)
    if (bbb === "Thấm tốt (BBB+)") {
        elAppTarget.textContent = "Đích Hệ Thần Kinh Trung Ương (CNS Targets). Cấu trúc nhỏ gọn, ưa mỡ nhẹ và ít nhóm cho hydro cho phép chất thấm tốt qua hàng rào máu não. Thích hợp điều trị: Bệnh lý thần kinh (Alzheimer, Parkinson, trầm cảm, động kinh). Lưu ý: Có nguy cơ độc tính thần kinh trung ương nếu đích tác dụng sinh học thực tế nằm ở ngoại vi.";
    } else {
        elAppTarget.textContent = "Đích Ngoại Vi (Peripheral Targets). Do đặc tính cồng kềnh hoặc phân cực cao, phân tử khó vượt qua hàng rào máu não. Đây là ưu điểm lớn giúp thiết kế các nhóm thuốc kháng sinh, thuốc tim mạch, chống viêm hoặc trị tiểu đường hoạt động hoàn toàn ở hệ tuần hoàn ngoại vi mà không sợ tác dụng phụ gây buồn ngủ hay ảo giác.";
    }

    // 3. Optimization suggestions
    let optSteps = [];
    if (p.MW > 500) optSteps.push("Cắt giảm bớt các mạch carbon cồng kềnh không tham gia tương tác pharmacophore để hạ MW.");
    if (p.ALOGP > 5.0) optSteps.push("Thêm các nhóm thế ưa nước (như -OH, -NH2, -COOH) để giảm LogP, nâng độ tan trong nước.");
    if (p.ALOGP < 1.0 && p.PSA > 110) optSteps.push("Este hóa hoặc alkyl hóa bớt các nhóm phân cực để tăng tính ưa mỡ (LogP) giúp tăng tính thấm.");
    if (p.ROTB > 10) optSteps.push("Đóng vòng hóa cấu trúc (conformational constraint) để giảm số liên kết xoay, giúp giảm hao hụt entropy khi gắn vào thụ thể đích.");
    if (pains.length > 0) optSteps.push(`Loại bỏ khung gây nhiễu (${pains[0].name}) và thay bằng các đồng phân đẳng cấu điện tử (bioisosteres) bền vững.`);
    
    if (optSteps.length === 0) {
        optSteps.push("Tính chất phân tử đã rất cân bằng. Đề xuất: Thực hiện sàng lọc ảo bổ sung hoặc tổng hợp hóa học kiểm tra hoạt lực sinh học (in vitro IC50).");
    }

    elAppOpt.innerHTML = optSteps.map(step => `• ${step}`).join('<br>');
}

// ── Helpers ─────────────────────────────────────────────────────
function round(val, dp) {
    if (val == null || isNaN(val)) return '—';
    return Number(Number(val).toFixed(dp));
}

function showError(msg) {
    elError.textContent = msg;
    elError.classList.remove('hidden');
}
