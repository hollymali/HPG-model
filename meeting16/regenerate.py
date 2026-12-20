"""Regenerate all Meeting 16 PDFs without reading saved simulations."""

import feedback
import figure1
import figure2
import figure3
import figure4
import visualize_rhythm_mechanisms


def main():
    # Build the standalone figures first so they can be reviewed during the sweeps.
    feedback.main()
    figure1.main()
    figure3.main()
    visualize_rhythm_mechanisms.save_figure()

    # Use the same 6,561 model runs for Figures 2A and 4.
    amplitudes = figure2.main()
    figure4.save_figure(amplitudes)


if __name__ == "__main__":
    main()
