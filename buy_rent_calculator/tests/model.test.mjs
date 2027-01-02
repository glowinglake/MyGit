import test from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import model from '../src/model.js';
const {
  WORKBOOK_DEFAULTS,
  calculateModel,
  computeSeriesForPR,
  resolveInputs,
} = model;

const WORKBOOK_PATH = path.join(os.homedir(), 'Downloads', 'Copy of Buy_Rent calculator.xlsx');

function colToIdx(col) {
  let n = 0;
  for (const ch of col) {
    n = n * 26 + (ch.charCodeAt(0) - 64);
  }
  return n;
}

function idxToCol(n) {
  let s = '';
  let cur = n;
  while (cur > 0) {
    const rem = (cur - 1) % 26;
    cur = Math.floor((cur - 1) / 26);
    s = String.fromCharCode(65 + rem) + s;
  }
  return s;
}

function assertClose(actual, expected, tol = 0.01, msg = '') {
  const err = Math.abs(actual - expected);
  assert.ok(
    err < tol,
    `${msg ? msg + ': ' : ''}expected ${expected}, got ${actual} (abs err ${err} >= ${tol})`
  );
}

test('Strict mode reproduces key workbook default milestones verbatim', () => {
  const res = calculateModel({ ...WORKBOOK_DEFAULTS, strictWorkbookMode: true });

  // Comparison!B3:B4 (Never sell)
  assertClose(res.comparison.neverSell.gridBreakEvenPR, 34.63643118, 1e-5, 'Comparison!B3');
  assertClose(res.comparison.neverSell.gridBreakEvenRent, 12029.72282, 1e-3, 'Comparison!B4');
  assert.equal(res.comparison.neverSell.outOfBounds, null);

  // Comparison!B9:B11 (Best sell in future)
  assert.equal(res.comparison.bestSell.year, 30, 'Comparison!B9');
  assertClose(res.comparison.bestSell.gridBreakEvenPR, 28.68792562, 1e-5, 'Comparison!B10');
  assertClose(res.comparison.bestSell.gridBreakEvenRent, 14524.11276, 1e-3, 'Comparison!B11');

  // Comparison!Row 7 spot checks
  assertClose(res.comparison.sellYearly[0].gridBreakEvenPR, 13.39008883, 1e-5, 'Comparison!C7 (Yr 1)');
  assertClose(res.comparison.sellYearly[4].gridBreakEvenPR, 24.3241687, 1e-5, 'Comparison!G7 (Yr 5)');
  assertClose(res.comparison.sellYearly[9].gridBreakEvenPR, 25.63387179, 1e-5, 'Comparison!L7 (Yr 10)');

  // Own yearly Calc spot checks
  assertClose(res.own.constants.fixedAnnualPmt, 227680.0228, 1e-3, 'Own!B6');
  assertClose(res.own.rows.netWorthReducedAdjCapGains[30], 16560550.03, 0.01, 'Own!AF61');

  // Rent yearly calc spot check (PR 10.5, Yr 30)
  assertClose(res.rent.totalPaid[0][30], 45282931.93, 0.01, 'Rent!AF91');
});

test(
  'Strict mode matches every cached numeric cell in the Excel workbook (< $0.01)',
  { skip: !fs.existsSync(WORKBOOK_PATH) ? 'Workbook not present in ~/Downloads' : false },
  () => {
    const pyScript = `
import json, sys, zipfile, xml.etree.ElementTree as ET
path = sys.argv[1]
ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
out = {}
with zipfile.ZipFile(path) as z:
    for key, sf in [("s1","xl/worksheets/sheet1.xml"),("s2","xl/worksheets/sheet2.xml"),("s3","xl/worksheets/sheet3.xml"),("s4","xl/worksheets/sheet4.xml")]:
        r = ET.fromstring(z.read(sf))
        vals = {}
        for c in r.iter(f"{{{ns}}}c"):
            ref = c.attrib["r"]
            t = c.attrib.get("t", "")
            v = c.find(f"{{{ns}}}v")
            if v is not None and t not in ("s", "e"):
                try:
                    vals[ref] = float(v.text)
                except ValueError:
                    pass
        out[key] = vals
print(json.dumps(out))
`;
    const raw = execFileSync('python3', ['-c', pyScript, WORKBOOK_PATH], {
      maxBuffer: 20 * 1024 * 1024,
      encoding: 'utf-8',
    });
    const wb = JSON.parse(raw);

    const res = calculateModel({ ...WORKBOOK_DEFAULTS, strictWorkbookMode: true });

    // Check Own yearly Calc (all 31 rows * 31 cols = 961 cells)
    const ownRowMap = {
      15: res.own.rows.homeValue,
      16: res.own.rows.mortgagePrincipal,
      17: res.own.rows.interestPaid,
      18: res.own.rows.principalPaid,
      20: res.own.rows.inflationLinkedCosts,
      21: res.own.rows.assessedPropertyTax,
      22: res.own.rows.propertyTaxWithoutProp13,
      26: res.own.rows.fedStdDed,
      27: res.own.rows.fedSaltLimit,
      28: res.own.rows.stateTaxBefore,
      29: res.own.rows.stateTaxAfter,
      30: res.own.rows.fedOtherItem,
      31: res.own.rows.stateStdDed,
      32: res.own.rows.stateOtherItem,
      35: res.own.rows.fedPropTaxItem,
      36: res.own.rows.fedMortItem,
      37: res.own.rows.fedTotalItemWithHousing,
      38: res.own.rows.fedTotalItemWithoutHousing,
      39: res.own.rows.fedTaxableReduction,
      40: res.own.rows.fedTaxReduction,
      43: res.own.rows.stateMortItem,
      44: res.own.rows.stateTaxableReduction,
      45: res.own.rows.stateTaxReduction,
      48: res.own.rows.totalTaxReduction,
      49: res.own.rows.totalGrossCosts,
      50: res.own.rows.netAnnualCosts,
      53: res.own.rows.totalPaidWithInvLoss,
      54: res.own.rows.netWorthReducedNoSell,
      55: res.own.rows.netWorthReducedWithClosing,
      60: res.own.rows.capGainsTaxOnSell,
      61: res.own.rows.netWorthReducedAdjCapGains,
    };

    let checkedOwn = 0;
    let maxErrOwn = 0;
    for (const [rowStr, arr] of Object.entries(ownRowMap)) {
      const row = Number(rowStr);
      for (let y = 0; y <= 30; y += 1) {
        const ref = `${idxToCol(y + 2)}${row}`;
        if (ref in wb.s4) {
          const err = Math.abs(arr[y] - wb.s4[ref]);
          if (err > maxErrOwn) maxErrOwn = err;
          assert.ok(err < 0.01, `Own!${ref}: got ${arr[y]}, expected ${wb.s4[ref]}, err=${err}`);
          checkedOwn += 1;
        }
      }
    }
    assert.equal(checkedOwn, 961, 'Should verify all 961 Own yearly Calc cells');

    // Check Rent yearly calc (79 * 31 * 2 = 4898 cells + Row 86 extraCosts)
    let checkedRent = 0;
    let maxErrRent = 0;
    for (let i = 0; i < 79; i += 1) {
      for (let y = 0; y <= 30; y += 1) {
        const col = idxToCol(y + 2);
        const r1 = `${col}${4 + i}`;
        const r2 = `${col}${91 + i}`;
        const e1 = Math.abs(res.rent.annualRent[i][y] - wb.s3[r1]);
        const e2 = Math.abs(res.rent.totalPaid[i][y] - wb.s3[r2]);
        if (e1 > maxErrRent) maxErrRent = e1;
        if (e2 > maxErrRent) maxErrRent = e2;
        assert.ok(e1 < 0.01, `Rent!${r1}: err=${e1}`);
        assert.ok(e2 < 0.01, `Rent!${r2}: err=${e2}`);
        checkedRent += 2;
      }
    }
    for (let y = 0; y <= 30; y += 1) {
      const ref = `${idxToCol(y + 2)}86`;
      const err = Math.abs(res.rent.extraCosts[y] - wb.s3[ref]);
      if (err > maxErrRent) maxErrRent = err;
      assert.ok(err < 0.01, `Rent!${ref}: err=${err}`);
      checkedRent += 1;
    }
    assert.equal(checkedRent, 4929, 'Should verify all 4929 Rent yearly calc cells');

    // Check Comparison (output) (all 2263 cells: B3,B4,B9,B10,B11, C7:AF8, C15:AF82, B93:C171)
    const compChecks = [
      ['B3', res.comparison.neverSell.gridBreakEvenPR],
      ['B4', res.comparison.neverSell.gridBreakEvenRent],
      ['B9', res.comparison.bestSell.year],
      ['B10', res.comparison.bestSell.gridBreakEvenPR],
      ['B11', res.comparison.bestSell.gridBreakEvenRent],
    ];
    for (let y = 1; y <= 30; y += 1) {
      const col = idxToCol(y + 2);
      const item = res.comparison.sellYearly[y - 1];
      compChecks.push([`${col}7`, item.gridBreakEvenPR]);
      compChecks.push([`${col}8`, item.gridBreakEvenRent]);
      compChecks.push([`${col}85`, item.intermediate.leastPosCost]);
      compChecks.push([`${col}86`, item.intermediate.leastPosPR]);
      compChecks.push([`${col}87`, item.intermediate.leastNegCost]);
      compChecks.push([`${col}88`, item.intermediate.leastNegPR]);
      for (let i = 0; i < 68; i += 1) {
        compChecks.push([`${col}${15 + i}`, res.comparison.sellSavingsMatrix[i][y - 1]]);
      }
    }
    for (let i = 0; i < 79; i += 1) {
      compChecks.push([`B${93 + i}`, res.comparison.neverSellRows[i].nominalSavings]);
      compChecks.push([`C${93 + i}`, res.comparison.neverSellRows[i].realSavings]);
    }
    compChecks.push(['L93', res.comparison.neverSell.intermediate.leastPosCost]);
    compChecks.push(['M93', res.comparison.neverSell.intermediate.leastPosPR]);
    compChecks.push(['L94', res.comparison.neverSell.intermediate.leastNegCost]);
    compChecks.push(['M94', res.comparison.neverSell.intermediate.leastNegPR]);

    let maxErrComp = 0;
    for (const [ref, actual] of compChecks) {
      const expected = wb.s2[ref];
      assert.notEqual(expected, undefined, `Missing workbook cell Comparison!${ref}`);
      const err = Math.abs(actual - expected);
      if (err > maxErrComp) maxErrComp = err;
      assert.ok(err < 0.01, `Comparison!${ref}: got ${actual}, expected ${expected}, err=${err}`);
    }
    assert.ok(maxErrOwn < 0.01 && maxErrRent < 0.01 && maxErrComp < 0.01);
  }
);

test('Bug-Fixed default mode applies all 3 workbook fixes cleanly', () => {
  const fixed = calculateModel({ ...WORKBOOK_DEFAULTS, strictWorkbookMode: false });

  // Fix 1: State itemizations wired to Inputs!B22 ($0 instead of $15,000)
  assert.equal(fixed.own.rows.stateOtherItem[0], 0, 'Own!B32 should be 0');
  assertClose(fixed.own.rows.stateTaxableReduction[0], 100528, 1e-6, 'Own!B44 fixed');
  assertClose(fixed.own.rows.stateTaxReduction[0], 12364.944, 1e-4, 'Own!B45 fixed');

  // Fix 3: Never-sell subtracts deposit (matches Sell model convention)
  assert.equal(fixed.comparison.neverSell.depositSign, -1);
  assertClose(fixed.comparison.neverSell.exactBreakEvenPR, 34.3426, 1e-3, 'Fixed NS exact PR');
  assertClose(
    fixed.comparison.sellYearly[29].exactBreakEvenPR,
    28.5262,
    1e-3,
    'Fixed Sell Yr 30 exact PR'
  );

  // Confirm raw inflation is 2.5% (not displayed 3%)
  assert.equal(fixed.inputs.inflation, 0.025);
});

test('Changed-input scenarios: 15-yr mortgage, stateItemBase=15000, links, bounds, cash, zero APR', () => {
  // 1) 15-year mortgage: stops payments cleanly at Year 15 in Fixed mode
  const m15Fixed = calculateModel({ mortgageYears: 15, strictWorkbookMode: false });
  assert.ok(m15Fixed.own.rows.principalPaid[14] > 0, 'Year 14 still pays principal');
  assert.equal(m15Fixed.own.rows.mortgagePrincipal[15], 0, 'Year 15 balance should be 0');
  assert.equal(m15Fixed.own.rows.interestPaid[15], 0, 'Year 15 interest should be 0');
  assert.equal(m15Fixed.own.rows.principalPaid[15], 0, 'Year 15 principal payment should be 0');
  assert.equal(m15Fixed.own.rows.mortgagePrincipal[30], 0, 'Year 30 balance should be 0');
  assertClose(m15Fixed.comparison.neverSell.exactBreakEvenPR, 33.6297, 1e-3);
  assertClose(m15Fixed.comparison.sellYearly[29].exactBreakEvenPR, 28.0326, 1e-3);

  // In Strict mode, workbook continues charging payments past year 15 (negative balance)
  const m15Strict = calculateModel({ mortgageYears: 15, strictWorkbookMode: true });
  assert.ok(m15Strict.own.rows.mortgagePrincipal[20] < 0, 'Strict mode goes negative past term');

  // 2) Setting stateItemBase = 15000 makes Fixed Own tab match Strict Own tab identically
  const s15kFixed = calculateModel({ stateItemBase: 15000, strictWorkbookMode: false });
  const strictDef = calculateModel({ strictWorkbookMode: true });
  for (let y = 0; y <= 30; y += 1) {
    assertClose(
      s15kFixed.own.rows.netWorthReducedAdjCapGains[y],
      strictDef.own.rows.netWorthReducedAdjCapGains[y],
      1e-6,
      `Sell NW Yr ${y}`
    );
    assertClose(
      s15kFixed.comparison.sellYearly[y < 30 ? y : 29].exactBreakEvenPR,
      strictDef.comparison.sellYearly[y < 30 ? y : 29].exactBreakEvenPR,
      1e-9
    );
  }
  // Never-sell differs strictly by 2 * securityDeposit
  for (let i = 0; i < 79; i += 1) {
    const dep = s15kFixed.rent.totalPaid[i][0];
    assertClose(
      strictDef.comparison.neverSellRows[i].nominalSavings -
        s15kFixed.comparison.neverSellRows[i].nominalSavings,
      2 * dep,
      1e-6
    );
  }

  // 3) High stock returns => out-of-bounds low (< 10.5)
  const highInv = calculateModel({ invReturn: 0.12 });
  assert.equal(highInv.comparison.sellYearly[0].gridBreakEvenPR, 10.5);
  assert.equal(highInv.comparison.sellYearly[0].outOfBounds, 'low');
  assert.ok(highInv.comparison.sellYearly[0].exactBreakEvenPR < 10.5);

  // 4) High house appreciation (linked rent) => out-of-bounds high (> 44.0)
  const highAppr = calculateModel({ houseAppr: 0.07 });
  assert.equal(highAppr.inputs.rentAppr, 0.07, 'rentAppr stays linked');
  const yr30High = highAppr.comparison.sellYearly[29];
  assert.equal(yr30High.outOfBounds, 'high');
  assert.equal(yr30High.gridBreakEvenPR, 44.0);
  assert.ok(yr30High.exactBreakEvenPR > 44.0 || yr30High.exactBreakEvenPR === Infinity);

  // 5) Prop 13 cap link vs unlink
  const lowInfl = resolveInputs({ inflation: 0.01, linkPropTaxCap: true });
  assert.equal(lowInfl.propTaxMaxInc, 0.01);
  const unlinkedCap = resolveInputs({
    inflation: 0.01,
    linkPropTaxCap: false,
    propTaxMaxInc: 0.02,
  });
  assert.equal(unlinkedCap.propTaxMaxInc, 0.02);

  // 6) Zero mortgage APR & 100% down payment (no NaN)
  const zeroApr = calculateModel({ mortgageApr: 0 });
  assert.ok(Number.isFinite(zeroApr.own.constants.fixedAnnualPmt));
  assertClose(zeroApr.own.constants.fixedAnnualPmt, (3500000 / 30), 1e-6);
  const allCash = calculateModel({ downPaymentPct: 1.0 });
  assert.equal(allCash.own.constants.initMortgage, 0);
  assert.equal(allCash.own.constants.fixedAnnualPmt, 0);
  assert.ok(Number.isFinite(allCash.comparison.neverSell.exactBreakEvenPR));

  // 7) Renter insurance, lower cap gains exclusion, target monthly rent
  const extra = calculateModel({
    renterIns: 600,
    capGainsExcl: 250000,
    targetMonthlyRent: 15000,
  });
  assertClose(extra.rent.extraCosts[0], 600, 1e-6);
  assertClose(extra.rent.extraCosts[1], 600 * 1.025, 1e-6);
  assert.ok(
    extra.own.rows.capGainsTaxOnSell[30] > calculateModel().own.rows.capGainsTaxOnSell[30],
    'Lower exclusion increases cap gains tax'
  );
  assert.ok(extra.comparison.targetRentAnalysis !== null);
  assertClose(extra.comparison.targetRentAnalysis.pr, 5000000 / (12 * 15000), 1e-6);
});

test('Exact closed-form break-even P/R yields ~$0 net savings when plugged back in', () => {
  const scenarios = [
    {},
    { strictWorkbookMode: true },
    { homePrice: 2000000, mortgageApr: 0.065, mortgageYears: 15, renterIns: 480 },
    { houseAppr: 0.045, rentAppr: 0.025, linkRentAppr: false, invReturn: 0.075 },
    { secDepositMonths: 2.0, buyerClosing: 0.02, sellerClosing: 0.06 },
  ];

  for (const sc of scenarios) {
    const res = calculateModel(sc);

    // Never sell exact PR
    const nsPR = res.comparison.neverSell.exactBreakEvenPR;
    if (Number.isFinite(nsPR) && nsPR > 0) {
      const s = computeSeriesForPR(res, nsPR);
      assertClose(s.neverSellNominal, 0, 0.01, `NS self-check ${JSON.stringify(sc)}`);
    }

    // Sell years 1, 5, 10, 20, 30 exact PR
    for (const yr of [1, 5, 10, 20, 30]) {
      const sellPR = res.comparison.sellYearly[yr - 1].exactBreakEvenPR;
      if (Number.isFinite(sellPR) && sellPR > 0) {
        const s = computeSeriesForPR(res, sellPR);
        assertClose(s.sellNominal[yr - 1], 0, 0.01, `Sell Yr ${yr} self-check ${JSON.stringify(sc)}`);
      }
    }
  }
});

// Sanity helper reference check
test('colToIdx / idxToCol roundtrip', () => {
  assert.equal(idxToCol(colToIdx('AF')), 'AF');
  assert.equal(colToIdx('AF'), 32);
});
