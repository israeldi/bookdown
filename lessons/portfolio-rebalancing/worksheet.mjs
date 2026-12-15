export function compareReturns(a1, b1, a2, b2) {
  const aAfterDay1 = 50 * (1 + a1 / 100);
  const bAfterDay1 = 50 * (1 + b1 / 100);
  const day1 = aAfterDay1 + bAfterDay1;
  const rebalanced = day1 * (1 + a2 / 200 + b2 / 200);
  const held = aAfterDay1 * (1 + a2 / 100) + bAfterDay1 * (1 + b2 / 100);
  const weightA = day1 > 0 ? aAfterDay1 / day1 : null;
  return { day1, rebalanced, held, weightA };
}

const form = typeof document === 'undefined' ? null : document.querySelector('#returns');
if (form) {
  const money = new Intl.NumberFormat('en-US', { style: 'currency', currency: 'USD' });
  const percent = new Intl.NumberFormat('en-US', { style: 'percent', maximumFractionDigits: 1 });
  const day1Cells = document.querySelectorAll('tbody td:first-of-type');
  const rebalancedCell = document.querySelector('#rebalanced');
  const heldCell = document.querySelector('#held');
  const weights = document.querySelector('#day2-weights');
  const message = document.querySelector('#message');

  function showResults() {
    const returns = Array.from(form.querySelectorAll('input'), (input) => input.valueAsNumber);
    const { day1, rebalanced, held, weightA } = compareReturns(...returns);
    if (![day1, rebalanced, held].every(Number.isFinite)) {
      message.textContent = 'Enter smaller finite percentages to compare the outcomes.';
      return;
    }
    message.textContent = '';
    for (const cell of day1Cells) {
      cell.textContent = money.format(day1);
    }
    rebalancedCell.textContent = money.format(rebalanced);
    heldCell.textContent = money.format(held);
    weights.textContent = weightA === null
      ? 'The portfolio is worth $0.00 at the start of day 2, so its weights are undefined.'
      : `Buy-and-hold weights at the start of day 2 are ${percent.format(weightA)} in asset A and ${percent.format(1 - weightA)} in asset B.`;
  }

  form.addEventListener('submit', (event) => {
    event.preventDefault();
    showResults();
  });
  form.addEventListener('reset', () => requestAnimationFrame(showResults));
}
