"""Regenerate all Meeting 16 PDFs without reading saved simulations."""

import feedback
import figure1
import figure2
import figure4
import plot_added_e2
import scn_minimum_rhythm_heatmap
import sleep_multiplier_rhythm_heatmap
import steepness_2d_heatmaps
import visualize_rhythm_mechanisms
from steepness_grid import steepness_grid


def main():
    # Build the standalone figures first so they can be reviewed during the sweeps.
    feedback.main()
    figure1.main()
    plot_added_e2.main()
    visualize_rhythm_mechanisms.save_figure()

    # The SCN and sleep sweeps each produce one panel for Figure 2.
    scn_minimum_rhythm_heatmap.main()
    sleep_multiplier_rhythm_heatmap.main()

    # Figures 2A and 4 use the same 6,561 model runs. Share only the summaries in memory.
    power, amplitudes = steepness_grid()
    steepness_2d_heatmaps.save_figure(power)
    figure4.save_figure(amplitudes)

    # Assemble the final page from the three newly written panel PDFs.
    figure2.main()


if __name__ == "__main__":
    main()
