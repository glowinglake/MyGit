(function (root, factory) {
  const api = factory();
  if (typeof module === 'object' && module.exports) {
    module.exports = api;
  }
  root.BuyRentCalc = root.BuyRentCalc || {};
  root.BuyRentCalc.model = api;
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

/**
 * Buy vs. Rent Calculator financial model.
 *
 * Faithful implementation of "Copy of Buy_Rent calculator.xlsx" across all 4 tabs:
 *   - Inputs
 *   - Own yearly Calc
 *   - Rent yearly calc
 *   - Comparison (output)
 *
 * By default (`strictWorkbookMode: false`), 3 workbook bugs are fixed:
 *   1. State itemizations (Inputs!B22) are wired to Own!B32 (workbook had =B30, Federal non-SALT).
 *   2. Mortgage payments stop after Length of mortgage (Inputs!B6) instead of always running to year 30.
 *   3. Never-sell outlook subtracts the security deposit instead of adding it (+B91 -> -B91).
 *
 * Enabling `strictWorkbookMode: true` reproduces every Excel cached value verbatim (< $0.01).
 */

const PR_MIN = 10.5;
const PR_STEP = 0.5;
const SELL_PR_COUNT = 68; // 10.5 .. 44.0
const RENT_PR_COUNT = 79; // 10.5 .. 49.5
const HORIZON_YEARS = 30; // Years 0 .. 30

const WORKBOOK_DEFAULTS = Object.freeze({
  // Baseline Purchase Info
  downPaymentPct: 0.3,
  mortgageApr: 0.05,
  mortgageYears: 30,
  homePrice: 5000000,

  // Economic
  houseAppr: 0.03,
  rentAppr: 0.03,
  linkRentAppr: true,
  invReturn: 0.05,
  inflation: 0.025, // Raw Excel value in Inputs!B13 (formatted as 3% in sheet)

  // Income tax info
  fedTaxRate: 0.37,
  saltLimit: 10000,
  stateTaxBefore: 14000,
  fedOtherItem: 15000,
  fedStdDed: 32000,
  stateTaxRate: 0.123,
  stateItemBase: 0,
  stateStdDed: 8472,
  fedMortLimit: 750000,
  stateMortLimit: 1000000,
  fedCapGains: 0.238,
  stateCapGains: 0.123,
  linkStateCapGains: true,
  capGainsExcl: 500000, // Own yearly Calc!B59

  // Property Tax Rate
  propTaxBase: 0.0118,
  propTaxMaxInc: 0.02,
  linkPropTaxCap: true,

  // Extra owning costs (annual)
  maint: 3000,
  hoa: 0,
  utilities: 2000,
  homeIns: 3000,

  // Extra renter costs
  secDepositMonths: 1.0, // Inputs!B40 stored as 1.0 (100% of 1 month's rent)
  renterIns: 0,

  // Home Closing costs
  buyerClosing: 0.01,
  sellerClosing: 0.035,

  // App options
  strictWorkbookMode: false,
  targetMonthlyRent: null,
});

const INPUT_METADATA = Object.freeze([
  {
    id: 'purchase',
    title: 'Baseline Purchase Info',
    defaultOpen: true,
    note: '',
    fields: [
      {
        key: 'downPaymentPct',
        cell: 'Inputs!B4',
        label: 'Down payment',
        unit: 'percent',
        step: 0.5,
        min: 0,
        max: 100,
        note: '',
      },
      {
        key: 'mortgageApr',
        cell: 'Inputs!B5',
        label: 'Mortgage rate APR',
        unit: 'percent',
        step: 0.125,
        min: 0,
        max: 25,
        note: '30-year mortgage rate',
      },
      {
        key: 'mortgageYears',
        cell: 'Inputs!B6',
        label: 'Length of mortgage (years)',
        unit: 'years',
        step: 1,
        min: 1,
        max: 50,
        note: '',
      },
      {
        key: 'homePrice',
        cell: 'Inputs!B7',
        label: 'Home price',
        unit: 'currency',
        step: 50000,
        min: 10000,
        max: 100000000,
        note: 'Used for tax exclusion levels; this has a milder effect on P/R break-even then you might think',
      },
    ],
  },
  {
    id: 'economic',
    title: 'Economic',
    defaultOpen: true,
    note: '',
    fields: [
      {
        key: 'houseAppr',
        cell: 'Inputs!B10',
        label: 'House Appreciation (%)',
        unit: 'percent',
        step: 0.1,
        min: -10,
        max: 20,
        note: 'This number is EXTREMEY relevant to the calculation - and the most controversial. This number is based on ~25 year Bay Area home and rent increases, with home prices adjusted for falling interest rates. See https://www.paragon-re.com/trend/annual-trends-overview-san-francisco-real-estate',
      },
      {
        key: 'rentAppr',
        cell: 'Inputs!B11',
        label: 'Rental Appreciation (%)',
        unit: 'percent',
        step: 0.1,
        min: -10,
        max: 20,
        linkKey: 'linkRentAppr',
        linkLabel: '= House Appr (B10)',
        linkFormula: '=B10',
        note: "I assume this is the same as house appreciation percent; I don't see reasons to believe P/R ratio should diverge going forward",
      },
      {
        key: 'invReturn',
        cell: 'Inputs!B12',
        label: 'Post-tax investment returns (%)',
        unit: 'percent',
        step: 0.1,
        min: -10,
        max: 25,
        note: 'EXTREMELY relevant. S&P 500 returns w/ dividends invested long-term average. Maybe be lower in taxable account due to dividend tax drag (up to 0.7%). See https://dqydj.com/sp-500-return-calculator/',
      },
      {
        key: 'inflation',
        cell: 'Inputs!B13',
        label: 'Inflation Rate',
        unit: 'percent',
        step: 0.1,
        min: 0,
        max: 15,
        note: 'Federal reserve expected inflation 10 years out. (Note: raw cell value is 2.50%, displayed as 3% in Excel due to 0% formatting.)',
      },
    ],
  },
  {
    id: 'tax',
    title: 'Income Tax Info',
    defaultOpen: false,
    note: 'Use your AGI to determine rate. AGI is basically net income less tax-free income (401k, FSA, tax-free bonds).',
    fields: [
      {
        key: 'fedTaxRate',
        cell: 'Inputs!B16',
        label: 'Federal marginal tax rate',
        unit: 'percent',
        step: 1,
        min: 0,
        max: 60,
        note: 'See tax tables; default is for $315k to $400k AGI. Use weighted averages if deductions take you to a lower marginal rate. Data at: https://en.wikipedia.org/wiki/Income_tax_in_the_United_States#Marginal_tax_rates_for_2018',
      },
      {
        key: 'saltLimit',
        cell: 'Inputs!B17',
        label: 'SALT limit',
        unit: 'currency',
        step: 1000,
        min: 0,
        max: 200000,
        note: 'should be true for everyone',
      },
      {
        key: 'stateTaxBefore',
        cell: 'Inputs!B18',
        label: 'State income taxes paid (before mortgage deduction)',
        unit: 'currency',
        step: 1000,
        min: 0,
        max: 500000,
        note: 'If > 14k (~$220k income for married), you can just put $14k due to SALT limits',
      },
      {
        key: 'fedOtherItem',
        cell: 'Inputs!B19',
        label: 'Federal itemized deductions other than SALT',
        unit: 'currency',
        step: 1000,
        min: 0,
        max: 500000,
        note: '',
      },
      {
        key: 'fedStdDed',
        cell: 'Inputs!B20',
        label: 'Federal standard deduction',
        unit: 'currency',
        step: 500,
        min: 0,
        max: 200000,
        note: '12k for single',
      },
      {
        key: 'stateTaxRate',
        cell: 'Inputs!B21',
        label: 'State marginal tax rate',
        unit: 'percent',
        step: 0.1,
        min: 0,
        max: 25,
        note: 'See tax tables; 9.3% is common for Married; band is $105k to $547k. Data at https://www.tax-brackets.org/californiataxtable',
      },
      {
        key: 'stateItemBase',
        cell: 'Inputs!B22',
        label: 'State itemizations (baseline)',
        unit: 'currency',
        step: 1000,
        min: 0,
        max: 500000,
        note: 'Fixed default mode wires this to Own!B32. In Strict Excel Parity Mode, Own!B32 ignores B22 and copies Federal non-SALT itemizations (B19 = $15,000).',
      },
      {
        key: 'stateStdDed',
        cell: 'Inputs!B23',
        label: 'State standard deduction',
        unit: 'currency',
        step: 500,
        min: 0,
        max: 100000,
        note: 'CA married; single is half',
      },
      {
        key: 'fedMortLimit',
        cell: 'Inputs!B24',
        label: 'Federal Mortgage principal itemization limit',
        unit: 'currency',
        step: 50000,
        min: 0,
        max: 10000000,
        note: 'Current tax law -- cannot deduct interest on more than this amount',
      },
      {
        key: 'stateMortLimit',
        cell: 'Inputs!B25',
        label: 'State Mortgage principal itemization limit',
        unit: 'currency',
        step: 50000,
        min: 0,
        max: 10000000,
        note: 'Law in California. Warning: California phases out itemized deductions for high-income taxpayers (>$194k single; >390k married). Calculator does not handle this. See https://www.ftb.ca.gov/forms/2018-california-tax-rates-and-exemptions.shtml#rid',
      },
      {
        key: 'fedCapGains',
        cell: 'Inputs!B26',
        label: 'Federal long-term cap gains rate',
        unit: 'percent',
        step: 0.1,
        min: 0,
        max: 50,
        note: 'This is rate for married taxable income > $480k (20% + NIV). This is used for determining taxes at home sell. note that home sell appreciation may be so large it straddles brackets - use this as an approximation',
      },
      {
        key: 'stateCapGains',
        cell: 'Inputs!B27',
        label: 'State long-term cap gains rate',
        unit: 'percent',
        step: 0.1,
        min: 0,
        max: 25,
        linkKey: 'linkStateCapGains',
        linkLabel: '= State Tax (B21)',
        linkFormula: '=B21',
        note: 'At least in CA, there is no long-term discount. This is also a very "loosy" number as appreciation straddles multiple brackets. Highest CA gains rate is 13.3%. 5% differences here seem to not swing break-even points significantly',
      },
      {
        key: 'capGainsExcl',
        cell: 'Own!B59',
        label: 'Cap gains exclusion (on sale)',
        unit: 'currency',
        step: 50000,
        min: 0,
        max: 5000000,
        note: 'Assume no inflation adjustments here ($500,000 married filing jointly; $250,000 single). Editable from Own yearly Calc!B59.',
      },
    ],
  },
  {
    id: 'propertyTax',
    title: 'Property Tax Rate',
    defaultOpen: false,
    note: '',
    fields: [
      {
        key: 'propTaxBase',
        cell: 'Inputs!B30',
        label: 'Baseline rate',
        unit: 'percent',
        step: 0.01,
        min: 0,
        max: 10,
        note: 'SF initial rate. CA counties are between 1% and 1.25%',
      },
      {
        key: 'propTaxMaxInc',
        cell: 'Inputs!B31',
        label: 'Max percent increase',
        unit: 'percent',
        step: 0.1,
        min: 0,
        max: 15,
        linkKey: 'linkPropTaxCap',
        linkLabel: '= Prop 13 cap (0%..2%)',
        linkFormula: '=MAX(0%, MIN(B13, 2%))',
        note: "CA Prop 13 Limits, limited by CPI. Volatility in inflation can further slow this down, but let's not worry about that",
      },
    ],
  },
  {
    id: 'ownCosts',
    title: 'Extra Owning Costs (annual)',
    defaultOpen: false,
    note: '',
    fields: [
      {
        key: 'maint',
        cell: 'Inputs!B34',
        label: 'Maintenance',
        unit: 'currency',
        step: 500,
        min: 0,
        max: 500000,
        note: 'Estimated using $1/sq-ft. 1% home value "rule" is too high in SF Bay where land value dominates',
      },
      {
        key: 'hoa',
        cell: 'Inputs!B35',
        label: 'HOA',
        unit: 'currency',
        step: 500,
        min: 0,
        max: 500000,
        note: '',
      },
      {
        key: 'utilities',
        cell: 'Inputs!B36',
        label: "Utilities renters don't pay",
        unit: 'currency',
        step: 250,
        min: 0,
        max: 100000,
        note: '$100 for sewage and water/month',
      },
      {
        key: 'homeIns',
        cell: 'Inputs!B37',
        label: 'Homeowners insurance',
        unit: 'currency',
        step: 250,
        min: 0,
        max: 100000,
        note: 'guesstimate from quotes',
      },
    ],
  },
  {
    id: 'rentCosts',
    title: 'Extra Renter Costs',
    defaultOpen: false,
    note: '',
    fields: [
      {
        key: 'secDepositMonths',
        cell: 'Inputs!B40',
        label: 'Security deposit (% months rent)',
        unit: 'percent',
        step: 10,
        min: 0,
        max: 600,
        note: 'Used for rental opportunity cost. (100% = 1 month of rent.)',
      },
      {
        key: 'renterIns',
        cell: 'Inputs!B41',
        label: "Renter's insurance (annual)",
        unit: 'currency',
        step: 100,
        min: 0,
        max: 50000,
        note: 'Based on my own',
      },
    ],
  },
  {
    id: 'closing',
    title: 'Home Closing Costs',
    defaultOpen: false,
    note: '',
    fields: [
      {
        key: 'buyerClosing',
        cell: 'Inputs!B44',
        label: 'Buyer',
        unit: 'percent',
        step: 0.25,
        min: 0,
        max: 20,
        note: 'averages from https://www.paragon-re.com/trend/buyer-and-seller-closing-costs-in-sf',
      },
      {
        key: 'sellerClosing',
        cell: 'Inputs!B45',
        label: 'Seller',
        unit: 'percent',
        step: 0.25,
        min: 0,
        max: 20,
        note: '',
      },
    ],
  },
]);

function finiteOr(value, fallback) {
  const n = Number(value);
  return Number.isFinite(n) ? n : fallback;
}

/**
 * Resolves linked formula fields and sanitizes input values.
 */
function resolveInputs(raw = {}) {
  const merged = { ...WORKBOOK_DEFAULTS, ...raw };
  const houseAppr = finiteOr(merged.houseAppr, WORKBOOK_DEFAULTS.houseAppr);
  const stateTaxRate = finiteOr(merged.stateTaxRate, WORKBOOK_DEFAULTS.stateTaxRate);
  const inflation = finiteOr(merged.inflation, WORKBOOK_DEFAULTS.inflation);

  const linkRentAppr = Boolean(merged.linkRentAppr);
  const linkStateCapGains = Boolean(merged.linkStateCapGains);
  const linkPropTaxCap = Boolean(merged.linkPropTaxCap);

  const targetRaw = merged.targetMonthlyRent;
  const targetMonthlyRent =
    targetRaw !== null && targetRaw !== '' && Number.isFinite(Number(targetRaw)) && Number(targetRaw) > 0
      ? Number(targetRaw)
      : null;

  return {
    downPaymentPct: Math.min(1, Math.max(0, finiteOr(merged.downPaymentPct, WORKBOOK_DEFAULTS.downPaymentPct))),
    mortgageApr: Math.max(0, finiteOr(merged.mortgageApr, WORKBOOK_DEFAULTS.mortgageApr)),
    mortgageYears: Math.max(0, Math.round(finiteOr(merged.mortgageYears, WORKBOOK_DEFAULTS.mortgageYears))),
    homePrice: Math.max(0, finiteOr(merged.homePrice, WORKBOOK_DEFAULTS.homePrice)),

    houseAppr,
    linkRentAppr,
    rentAppr: linkRentAppr ? houseAppr : finiteOr(merged.rentAppr, WORKBOOK_DEFAULTS.rentAppr),
    invReturn: finiteOr(merged.invReturn, WORKBOOK_DEFAULTS.invReturn),
    inflation,

    fedTaxRate: Math.max(0, finiteOr(merged.fedTaxRate, WORKBOOK_DEFAULTS.fedTaxRate)),
    saltLimit: Math.max(0, finiteOr(merged.saltLimit, WORKBOOK_DEFAULTS.saltLimit)),
    stateTaxBefore: Math.max(0, finiteOr(merged.stateTaxBefore, WORKBOOK_DEFAULTS.stateTaxBefore)),
    fedOtherItem: Math.max(0, finiteOr(merged.fedOtherItem, WORKBOOK_DEFAULTS.fedOtherItem)),
    fedStdDed: Math.max(0, finiteOr(merged.fedStdDed, WORKBOOK_DEFAULTS.fedStdDed)),
    stateTaxRate: Math.max(0, stateTaxRate),
    stateItemBase: Math.max(0, finiteOr(merged.stateItemBase, WORKBOOK_DEFAULTS.stateItemBase)),
    stateStdDed: Math.max(0, finiteOr(merged.stateStdDed, WORKBOOK_DEFAULTS.stateStdDed)),
    fedMortLimit: Math.max(0, finiteOr(merged.fedMortLimit, WORKBOOK_DEFAULTS.fedMortLimit)),
    stateMortLimit: Math.max(0, finiteOr(merged.stateMortLimit, WORKBOOK_DEFAULTS.stateMortLimit)),
    fedCapGains: Math.max(0, finiteOr(merged.fedCapGains, WORKBOOK_DEFAULTS.fedCapGains)),
    linkStateCapGains,
    stateCapGains: linkStateCapGains
      ? Math.max(0, stateTaxRate)
      : Math.max(0, finiteOr(merged.stateCapGains, WORKBOOK_DEFAULTS.stateCapGains)),
    capGainsExcl: Math.max(0, finiteOr(merged.capGainsExcl, WORKBOOK_DEFAULTS.capGainsExcl)),

    propTaxBase: Math.max(0, finiteOr(merged.propTaxBase, WORKBOOK_DEFAULTS.propTaxBase)),
    linkPropTaxCap,
    propTaxMaxInc: linkPropTaxCap
      ? Math.max(0, Math.min(inflation, 0.02))
      : Math.max(0, finiteOr(merged.propTaxMaxInc, WORKBOOK_DEFAULTS.propTaxMaxInc)),

    maint: Math.max(0, finiteOr(merged.maint, WORKBOOK_DEFAULTS.maint)),
    hoa: Math.max(0, finiteOr(merged.hoa, WORKBOOK_DEFAULTS.hoa)),
    utilities: Math.max(0, finiteOr(merged.utilities, WORKBOOK_DEFAULTS.utilities)),
    homeIns: Math.max(0, finiteOr(merged.homeIns, WORKBOOK_DEFAULTS.homeIns)),

    secDepositMonths: Math.max(0, finiteOr(merged.secDepositMonths, WORKBOOK_DEFAULTS.secDepositMonths)),
    renterIns: Math.max(0, finiteOr(merged.renterIns, WORKBOOK_DEFAULTS.renterIns)),

    buyerClosing: Math.max(0, finiteOr(merged.buyerClosing, WORKBOOK_DEFAULTS.buyerClosing)),
    sellerClosing: Math.max(0, finiteOr(merged.sellerClosing, WORKBOOK_DEFAULTS.sellerClosing)),

    strictWorkbookMode: Boolean(merged.strictWorkbookMode),
    targetMonthlyRent,
  };
}

/**
 * Matches Excel's MATCH(lookup, descArray, -1):
 * returns the 0-based index of the smallest value >= lookup in a descending array.
 */
function excelMatchDesc(lookup, descArr) {
  let best = 0;
  for (let i = 0; i < descArr.length; i += 1) {
    if (descArr[i] >= lookup) {
      best = i;
    } else {
      break;
    }
  }
  return best;
}

/**
 * Computes workbook-style 0.5-step grid linear interpolation break-even P/R.
 */
function computeGridBreakEven(savingsCol, prRatios, homePrice) {
  const n = savingsCol.length;
  const first = savingsCol[0];
  const last = savingsCol[n - 1];

  // Excel: MIN(IF(range > 0, range, first - 1))
  let leastPosCost = Infinity;
  for (let i = 0; i < n; i += 1) {
    const v = savingsCol[i] > 0 ? savingsCol[i] : first - 1;
    if (v < leastPosCost) leastPosCost = v;
  }
  const leastPosIdx = excelMatchDesc(leastPosCost, savingsCol);
  const leastPosPR = prRatios[leastPosIdx];

  // Excel: -MIN(IF(range < 0, -range, -last + 1))
  let minNegFlipped = Infinity;
  for (let i = 0; i < n; i += 1) {
    const v = savingsCol[i] < 0 ? -savingsCol[i] : -last + 1;
    if (v < minNegFlipped) minNegFlipped = v;
  }
  const leastNegCost = -minNegFlipped;
  const leastNegIdx = excelMatchDesc(leastNegCost, savingsCol);
  const leastNegPR = prRatios[leastNegIdx];

  let outOfBounds = null;
  if (first <= 0) {
    outOfBounds = 'low';
  } else if (last >= 0) {
    outOfBounds = 'high';
  }

  let gridBreakEvenPR;
  if (outOfBounds === 'low') {
    gridBreakEvenPR = prRatios[0];
  } else if (outOfBounds === 'high') {
    gridBreakEvenPR = prRatios[n - 1];
  } else if (leastPosCost === leastNegCost || leastNegPR === leastPosPR) {
    gridBreakEvenPR = leastPosPR;
  } else {
    gridBreakEvenPR =
      (leastPosCost / (leastPosCost - leastNegCost)) * (leastNegPR - leastPosPR) + leastPosPR;
  }

  const gridBreakEvenRent =
    homePrice > 0 && gridBreakEvenPR > 0 && Number.isFinite(gridBreakEvenPR)
      ? homePrice / (gridBreakEvenPR * 12)
      : 0;

  return {
    gridBreakEvenPR,
    gridBreakEvenRent,
    outOfBounds,
    intermediate: {
      leastPosCost,
      leastPosPR,
      leastNegCost,
      leastNegPR,
    },
  };
}

/**
 * Computes closed-form unclamped break-even P/R from linear rent model:
 *   rentTotal(PR, y) = linearA[y] / PR + linearB[y]
 * Break-even solves:
 *   linearA[y]/PR + linearB[y] + depositSign * (linearA[0]/PR) = ownCost
 *   => PR = (linearA[y] + depositSign * linearA[0]) / (ownCost - linearB[y])
 */
function computeExactBreakEven(num, denom, homePrice) {
  if (homePrice <= 0) {
    return { exactBreakEvenPR: NaN, exactBreakEvenRent: 0 };
  }
  if (denom <= 0) {
    // Own cost <= renter extra costs alone => Buying wins at every positive rent
    return { exactBreakEvenPR: Infinity, exactBreakEvenRent: 0 };
  }
  if (num <= 0) {
    return { exactBreakEvenPR: 0, exactBreakEvenRent: Infinity };
  }
  const exactBreakEvenPR = num / denom;
  const exactBreakEvenRent = homePrice / (exactBreakEvenPR * 12);
  return { exactBreakEvenPR, exactBreakEvenRent };
}

/**
 * Evaluates the full Buy vs. Rent model for the given raw inputs.
 */
function calculateModel(rawInputs = {}) {
  const inputs = resolveInputs(rawInputs);
  const strict = inputs.strictWorkbookMode;
  const years = Array.from({ length: HORIZON_YEARS + 1 }, (_, i) => i);
  const prRatios = Array.from({ length: RENT_PR_COUNT }, (_, i) => PR_MIN + i * PR_STEP);

  // ---- Own yearly Calc: Computed constants ----
  const downPayment = inputs.downPaymentPct * inputs.homePrice;
  const initMortgage = (1 - inputs.downPaymentPct) * inputs.homePrice;
  let fixedRatePct = 0;
  if (initMortgage > 0 && inputs.mortgageYears > 0) {
    if (inputs.mortgageApr === 0) {
      fixedRatePct = 1 / inputs.mortgageYears;
    } else {
      fixedRatePct =
        inputs.mortgageApr / (1 - Math.pow(1 + inputs.mortgageApr, -inputs.mortgageYears));
    }
  }
  const fixedAnnualPmt = fixedRatePct * initMortgage;
  const initInflCosts = inputs.maint + inputs.hoa + inputs.utilities + inputs.homeIns;
  const totalInitCosts = downPayment + inputs.buyerClosing * inputs.homePrice;
  const overallCapGains = inputs.stateCapGains + inputs.fedCapGains;
  const capGainsExcl = inputs.capGainsExcl;

  // Allocate arrays for Own yearly Calc (Years 0..30)
  const makeArr = () => new Array(HORIZON_YEARS + 1).fill(0);
  const homeValue = makeArr(); // Row 15
  const mortgagePrincipal = makeArr(); // Row 16
  const interestPaid = makeArr(); // Row 17
  const principalPaid = makeArr(); // Row 18
  const inflationLinkedCosts = makeArr(); // Row 20
  const assessedPropertyTax = makeArr(); // Row 21
  const propertyTaxWithoutProp13 = makeArr(); // Row 22
  const fedStdDed = makeArr(); // Row 26
  const fedSaltLimit = makeArr(); // Row 27
  const stateTaxBefore = makeArr(); // Row 28
  const stateTaxAfter = makeArr(); // Row 29
  const fedOtherItem = makeArr(); // Row 30
  const stateStdDed = makeArr(); // Row 31
  const stateOtherItem = makeArr(); // Row 32
  const fedPropTaxItem = makeArr(); // Row 35
  const fedMortItem = makeArr(); // Row 36
  const fedTotalItemWithHousing = makeArr(); // Row 37
  const fedTotalItemWithoutHousing = makeArr(); // Row 38
  const fedTaxableReduction = makeArr(); // Row 39
  const fedTaxReduction = makeArr(); // Row 40
  const stateMortItem = makeArr(); // Row 43
  const stateTaxableReduction = makeArr(); // Row 44
  const stateTaxReduction = makeArr(); // Row 45
  const totalTaxReduction = makeArr(); // Row 48
  const totalGrossCosts = makeArr(); // Row 49
  const netAnnualCosts = makeArr(); // Row 50
  const totalPaidWithInvLoss = makeArr(); // Row 53
  const netWorthReducedNoSell = makeArr(); // Row 54
  const netWorthReducedWithClosing = makeArr(); // Row 55
  const capGainsTaxOnSell = makeArr(); // Row 60
  const netWorthReducedAdjCapGains = makeArr(); // Row 61

  for (let y = 0; y <= HORIZON_YEARS; y += 1) {
    homeValue[y] = y === 0 ? inputs.homePrice : (1 + inputs.houseAppr) * homeValue[y - 1];

    if (strict) {
      // Exact Excel formula: principal continues past mortgageYears if != 30
      mortgagePrincipal[y] = y === 0 ? initMortgage : mortgagePrincipal[y - 1] - principalPaid[y - 1];
      interestPaid[y] = inputs.mortgageApr * mortgagePrincipal[y];
      principalPaid[y] = y === 30 ? 0 : fixedAnnualPmt - interestPaid[y];
    } else {
      // Fixed: clamp balance >= 0 and stop mortgage payments after mortgageYears
      let p = y === 0 ? initMortgage : Math.max(0, mortgagePrincipal[y - 1] - principalPaid[y - 1]);
      if (p < 1e-6 || y >= inputs.mortgageYears) {
        p = 0;
      }
      mortgagePrincipal[y] = p;
      interestPaid[y] = inputs.mortgageApr * p;
      principalPaid[y] =
        y < inputs.mortgageYears && p > 0 ? Math.min(p, Math.max(0, fixedAnnualPmt - interestPaid[y])) : 0;
    }

    inflationLinkedCosts[y] =
      y === 0 ? initInflCosts : (1 + inputs.inflation) * inflationLinkedCosts[y - 1];

    assessedPropertyTax[y] =
      y === 0
        ? inputs.propTaxBase * homeValue[y]
        : Math.min(
            inputs.propTaxBase * homeValue[y],
            (1 + inputs.propTaxMaxInc) * assessedPropertyTax[y - 1]
          );
    propertyTaxWithoutProp13[y] = inputs.propTaxBase * homeValue[y];

    fedStdDed[y] = y === 0 ? inputs.fedStdDed : fedStdDed[y - 1] * (1 + inputs.inflation);
    fedSaltLimit[y] = inputs.saltLimit;
    stateTaxBefore[y] =
      y === 0 ? inputs.stateTaxBefore : stateTaxBefore[y - 1] * (1 + inputs.inflation);
    fedOtherItem[y] = y === 0 ? inputs.fedOtherItem : fedOtherItem[y - 1] * (1 + inputs.inflation);
    stateStdDed[y] = y === 0 ? inputs.stateStdDed : stateStdDed[y - 1] * (1 + inputs.inflation);

    if (strict) {
      // Workbook bug: Own!B32 references B30 (Federal other itemizations) instead of Inputs!B22
      stateOtherItem[y] = y === 0 ? fedOtherItem[0] : stateOtherItem[y - 1] * (1 + inputs.inflation);
    } else {
      // Fixed: Own!B32 uses Inputs!B22 (State itemizations baseline)
      stateOtherItem[y] =
        y === 0 ? inputs.stateItemBase : stateOtherItem[y - 1] * (1 + inputs.inflation);
    }

    // State taxes (Own rows 43..45)
    stateMortItem[y] = Math.min(interestPaid[y], inputs.mortgageApr * inputs.stateMortLimit);
    stateTaxableReduction[y] =
      Math.max(stateStdDed[y], stateOtherItem[y] + stateMortItem[y] + assessedPropertyTax[y]) -
      Math.max(stateStdDed[y], stateOtherItem[y]);
    stateTaxReduction[y] = inputs.stateTaxRate * stateTaxableReduction[y];

    // State income taxes paid after mortgage deduction (Own row 29)
    stateTaxAfter[y] = stateTaxBefore[y] - stateTaxReduction[y];

    // Federal taxes (Own rows 35..40)
    fedPropTaxItem[y] = Math.min(
      Math.max(fedSaltLimit[y] - stateTaxAfter[y], 0),
      assessedPropertyTax[y]
    );
    fedMortItem[y] = Math.min(interestPaid[y], inputs.mortgageApr * inputs.fedMortLimit);
    fedTotalItemWithHousing[y] =
      Math.min(fedSaltLimit[y], fedPropTaxItem[y] + stateTaxAfter[y]) +
      fedOtherItem[y] +
      fedMortItem[y];
    fedTotalItemWithoutHousing[y] = fedOtherItem[y] + Math.min(fedSaltLimit[y], stateTaxBefore[y]);
    fedTaxableReduction[y] =
      Math.max(fedTotalItemWithHousing[y], fedStdDed[y]) -
      Math.max(fedTotalItemWithoutHousing[y], fedStdDed[y]);
    fedTaxReduction[y] = inputs.fedTaxRate * fedTaxableReduction[y];

    // Totals (Own rows 48..55, 60..61)
    totalTaxReduction[y] = fedTaxReduction[y] + stateTaxReduction[y];
    totalGrossCosts[y] =
      interestPaid[y] + principalPaid[y] + inflationLinkedCosts[y] + assessedPropertyTax[y];
    netAnnualCosts[y] = totalGrossCosts[y] - totalTaxReduction[y];

    totalPaidWithInvLoss[y] =
      y === 0
        ? totalInitCosts
        : (1 + inputs.invReturn) * totalPaidWithInvLoss[y - 1] + netAnnualCosts[y - 1];
    netWorthReducedNoSell[y] = totalPaidWithInvLoss[y] - (homeValue[y] - mortgagePrincipal[y]);
    netWorthReducedWithClosing[y] = netWorthReducedNoSell[y] + inputs.sellerClosing * homeValue[y];
    capGainsTaxOnSell[y] =
      overallCapGains * Math.max(0, homeValue[y] - inputs.homePrice - capGainsExcl);
    netWorthReducedAdjCapGains[y] = netWorthReducedWithClosing[y] + capGainsTaxOnSell[y];
  }

  // ---- Rent yearly calc ----
  const extraCosts = makeArr(); // Row 86
  for (let y = 0; y <= HORIZON_YEARS; y += 1) {
    extraCosts[y] = y === 0 ? inputs.renterIns : (1 + inputs.inflation) * extraCosts[y - 1];
  }

  // Linear decomposition for exact closed-form rent & break-even at any P/R:
  //   rentTotal(PR, y) = linearA[y] / PR + linearB[y]
  const linearA = makeArr();
  const linearB = makeArr();
  const unitAnnualRent = makeArr();
  for (let y = 0; y <= HORIZON_YEARS; y += 1) {
    unitAnnualRent[y] = y === 0 ? inputs.homePrice : unitAnnualRent[y - 1] * (1 + inputs.rentAppr);
  }
  linearA[0] = (inputs.secDepositMonths / 12) * unitAnnualRent[0];
  linearB[0] = 0;
  for (let y = 1; y <= HORIZON_YEARS; y += 1) {
    linearA[y] = (1 + inputs.invReturn) * linearA[y - 1] + unitAnnualRent[y - 1];
    linearB[y] = (1 + inputs.invReturn) * linearB[y - 1] + extraCosts[y - 1];
  }

  const annualRent = new Array(RENT_PR_COUNT);
  const totalPaid = new Array(RENT_PR_COUNT);
  for (let i = 0; i < RENT_PR_COUNT; i += 1) {
    const pr = prRatios[i];
    const ra = makeArr();
    const rt = makeArr();
    for (let y = 0; y <= HORIZON_YEARS; y += 1) {
      ra[y] = y === 0 ? inputs.homePrice / pr : ra[y - 1] * (1 + inputs.rentAppr);
    }
    rt[0] = (inputs.secDepositMonths / 12) * ra[0];
    for (let y = 1; y <= HORIZON_YEARS; y += 1) {
      rt[y] = (1 + inputs.invReturn) * rt[y - 1] + ra[y - 1] + extraCosts[y - 1];
    }
    annualRent[i] = ra;
    totalPaid[i] = rt;
  }

  // ---- Comparison (output): Sell home in future (Years 1..30, PR 10.5..44.0) ----
  const sellPrRatios = prRatios.slice(0, SELL_PR_COUNT);
  const sellMonthlyRents = sellPrRatios.map((pr) => (inputs.homePrice > 0 ? inputs.homePrice / (pr * 12) : 0));

  const sellSavingsMatrix = Array.from({ length: SELL_PR_COUNT }, (_, i) => {
    const row = new Array(HORIZON_YEARS);
    for (let y = 1; y <= HORIZON_YEARS; y += 1) {
      const inflationFactor = Math.pow(1 - inputs.inflation, y);
      row[y - 1] =
        (totalPaid[i][y] - netWorthReducedAdjCapGains[y] - totalPaid[i][0]) * inflationFactor;
    }
    return row;
  });

  const sellYearly = [];
  for (let y = 1; y <= HORIZON_YEARS; y += 1) {
    const col = new Array(SELL_PR_COUNT);
    for (let i = 0; i < SELL_PR_COUNT; i += 1) {
      col[i] = sellSavingsMatrix[i][y - 1];
    }
    const grid = computeGridBreakEven(col, sellPrRatios, inputs.homePrice);
    const exact = computeExactBreakEven(
      linearA[y] - linearA[0],
      netWorthReducedAdjCapGains[y] - linearB[y],
      inputs.homePrice
    );
    sellYearly.push({
      year: y,
      ...grid,
      ...exact,
    });
  }

  // Best year to sell (workbook: B9 = year of MIN(break-even rent), B10 = MAX(grid PR), B11 = MIN(grid rent))
  let bestSellGrid = sellYearly[0];
  let bestSellExact = sellYearly[0];
  for (let i = 1; i < sellYearly.length; i += 1) {
    const item = sellYearly[i];
    if (item.gridBreakEvenRent < bestSellGrid.gridBreakEvenRent) {
      bestSellGrid = item;
    }
    if (item.exactBreakEvenRent < bestSellExact.exactBreakEvenRent) {
      bestSellExact = item;
    }
  }
  const bestSell = {
    year: bestSellGrid.year,
    gridBreakEvenPR: bestSellGrid.gridBreakEvenPR,
    gridBreakEvenRent: bestSellGrid.gridBreakEvenRent,
    exactBreakEvenPR: bestSellGrid.exactBreakEvenPR,
    exactBreakEvenRent: bestSellGrid.exactBreakEvenRent,
    outOfBounds: bestSellGrid.outOfBounds,
    exactBestYear: bestSellExact.year,
    exactBestPR: bestSellExact.exactBreakEvenPR,
    exactBestRent: bestSellExact.exactBreakEvenRent,
  };

  // ---- Comparison (output): Never sell model (Year 30, PR 10.5..49.5) ----
  // Workbook bug: Comparison!B93:B171 uses + 'Rent yearly calc'!B91 instead of - B91
  const depositSign = strict ? 1 : -1;
  const inflFactor30 = Math.pow(1 - inputs.inflation, HORIZON_YEARS);
  const neverSellNominalCol = new Array(RENT_PR_COUNT);
  const neverSellRows = new Array(RENT_PR_COUNT);

  for (let i = 0; i < RENT_PR_COUNT; i += 1) {
    const pr = prRatios[i];
    const nominalSavings =
      totalPaid[i][HORIZON_YEARS] - netWorthReducedNoSell[HORIZON_YEARS] + depositSign * totalPaid[i][0];
    const realSavings = nominalSavings * inflFactor30;
    neverSellNominalCol[i] = nominalSavings;
    neverSellRows[i] = {
      pr,
      monthlyRent: inputs.homePrice > 0 ? inputs.homePrice / (pr * 12) : 0,
      nominalSavings,
      realSavings,
    };
  }

  const nsGrid = computeGridBreakEven(neverSellNominalCol, prRatios, inputs.homePrice);
  const nsExact = computeExactBreakEven(
    linearA[HORIZON_YEARS] + depositSign * linearA[0],
    netWorthReducedNoSell[HORIZON_YEARS] - linearB[HORIZON_YEARS],
    inputs.homePrice
  );
  const neverSell = {
    ...nsGrid,
    ...nsExact,
    depositSign,
  };

  // ---- Optional Target Monthly Rent Analysis ----
  let targetRentAnalysis = null;
  if (inputs.targetMonthlyRent !== null && inputs.homePrice > 0) {
    const monthlyRent = inputs.targetMonthlyRent;
    const pr = inputs.homePrice / (12 * monthlyRent);
    const rentTotalByYear = years.map((y) => linearA[y] / pr + linearB[y]);
    const rentAnnualByYear = years.map((y) => unitAnnualRent[y] / pr);
    const sellNominalByYear = [];
    const sellRealByYear = [];
    let breakEvenHoldingYear = null;

    for (let y = 1; y <= HORIZON_YEARS; y += 1) {
      const nom = rentTotalByYear[y] - netWorthReducedAdjCapGains[y] - rentTotalByYear[0];
      const real = nom * Math.pow(1 - inputs.inflation, y);
      sellNominalByYear.push(nom);
      sellRealByYear.push(real);
      if (breakEvenHoldingYear === null && nom >= 0) {
        breakEvenHoldingYear = y;
      }
    }

    const neverSellNominal =
      rentTotalByYear[HORIZON_YEARS] -
      netWorthReducedNoSell[HORIZON_YEARS] +
      depositSign * rentTotalByYear[0];
    const neverSellReal = neverSellNominal * inflFactor30;

    // Closest grid row in Sell matrix (0..67)
    let closestSellIndex = 0;
    let bestDiff = Infinity;
    for (let i = 0; i < sellPrRatios.length; i += 1) {
      const diff = Math.abs(sellPrRatios[i] - pr);
      if (diff < bestDiff) {
        bestDiff = diff;
        closestSellIndex = i;
      }
    }

    // Closest grid row in Rent/Never-Sell table (0..78)
    let closestRentIndex = 0;
    bestDiff = Infinity;
    for (let i = 0; i < prRatios.length; i += 1) {
      const diff = Math.abs(prRatios[i] - pr);
      if (diff < bestDiff) {
        bestDiff = diff;
        closestRentIndex = i;
      }
    }

    targetRentAnalysis = {
      monthlyRent,
      pr,
      closestSellIndex,
      closestRentIndex,
      rentTotalByYear,
      rentAnnualByYear,
      sellNominalByYear,
      sellRealByYear,
      neverSellNominal,
      neverSellReal,
      breakEvenHoldingYear,
    };
  }

  return {
    inputs,
    own: {
      constants: {
        downPayment,
        initMortgage,
        fixedRatePct,
        fixedAnnualPmt,
        initInflCosts,
        totalInitCosts,
        overallCapGains,
        capGainsExcl,
      },
      years,
      rows: {
        homeValue,
        mortgagePrincipal,
        interestPaid,
        principalPaid,
        inflationLinkedCosts,
        assessedPropertyTax,
        propertyTaxWithoutProp13,
        fedStdDed,
        fedSaltLimit,
        stateTaxBefore,
        stateTaxAfter,
        fedOtherItem,
        stateStdDed,
        stateOtherItem,
        fedPropTaxItem,
        fedMortItem,
        fedTotalItemWithHousing,
        fedTotalItemWithoutHousing,
        fedTaxableReduction,
        fedTaxReduction,
        stateMortItem,
        stateTaxableReduction,
        stateTaxReduction,
        totalTaxReduction,
        totalGrossCosts,
        netAnnualCosts,
        totalPaidWithInvLoss,
        netWorthReducedNoSell,
        netWorthReducedWithClosing,
        capGainsTaxOnSell,
        netWorthReducedAdjCapGains,
      },
    },
    rent: {
      prRatios,
      years,
      extraCosts,
      annualRent,
      totalPaid,
      linearA,
      linearB,
    },
    comparison: {
      sellPrRatios,
      sellMonthlyRents,
      sellSavingsMatrix,
      sellYearly,
      bestSell,
      neverSellRows,
      neverSell,
      targetRentAnalysis,
    },
  };
}

/**
 * Helper to compute net savings arrays for any arbitrary P/R ratio
 * (used by charts when user inspects a specific row).
 */
function computeSeriesForPR(result, pr) {
  const { inputs, own, rent } = result;
  const safePr = pr > 0 ? pr : 25;
  const depositSign = inputs.strictWorkbookMode ? 1 : -1;

  const rentTotal = rent.years.map((y) => rent.linearA[y] / safePr + rent.linearB[y]);
  const rentNetOfDeposit = rentTotal.map((val, y) => (y === 0 ? 0 : val - rentTotal[0]));
  const sellNominal = [];
  const sellReal = [];
  for (let y = 1; y <= HORIZON_YEARS; y += 1) {
    const nom = rentTotal[y] - own.rows.netWorthReducedAdjCapGains[y] - rentTotal[0];
    const real = nom * Math.pow(1 - inputs.inflation, y);
    sellNominal.push(nom);
    sellReal.push(real);
  }
  const neverSellNominal =
    rentTotal[HORIZON_YEARS] -
    own.rows.netWorthReducedNoSell[HORIZON_YEARS] +
    depositSign * rentTotal[0];
  const neverSellReal = neverSellNominal * Math.pow(1 - inputs.inflation, HORIZON_YEARS);

  return {
    pr: safePr,
    monthlyRent: inputs.homePrice > 0 ? inputs.homePrice / (safePr * 12) : 0,
    rentTotal,
    rentNetOfDeposit,
    sellNominal,
    sellReal,
    neverSellNominal,
    neverSellReal,
  };
}

  return {
    PR_MIN,
    PR_STEP,
    SELL_PR_COUNT,
    RENT_PR_COUNT,
    HORIZON_YEARS,
    WORKBOOK_DEFAULTS,
    INPUT_METADATA,
    resolveInputs,
    calculateModel,
    computeSeriesForPR,
  };
});
