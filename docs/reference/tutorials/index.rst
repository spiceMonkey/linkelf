Tutorials
=========

Seven lessons, in order, from a standard's reference link read by the statistical engine to a design of one's own. Each teaches
one idea of LinkElf and uses what the lessons before it taught; the :doc:`user guide </guide/index>` is the place for a task once
the ideas are clear. Every lesson is a script that runs when this manual is built, so each number on its page is the run's own, and
the page ends with the time the run took (under a minute each). Each page downloads as a Jupyter notebook and as a Python file,
from the links at its foot, and runs on what the repository carries: a lesson makes its own channels and reads no outside data. To
run one, install LinkElf (:doc:`/guide/install`) and run the file with ``uv run --no-sync python``, or open the notebook.

#. :doc:`A standard's reference link </auto_examples/tutorials/plot_tutorial_1_reference_link>`: a channel made in the script, a
   standard's values read into a profile, the standard's reference link around the channel, and what the statistical engine reads
   of it: the pulse at the slicer, the distribution of the noise and interference there, its bathtub and the eye at any error ratio;
   how to read a result and its provenance; and the figure the clause judges a channel by, with the benchmark the engine is
   measured against.
#. :doc:`A link from blocks, in both engines </auto_examples/tutorials/plot_tutorial_2_blocks_two_engines>`: blocks and their stages,
   a link as data, ``configure``, the statistical walk and the time-domain count of the same link, and where each can answer.
#. :doc:`Inside the time-domain run </auto_examples/tutorials/plot_tutorial_3_inside_time_domain>`: the waveform after each block,
   the eye, the decisions and the errors, and an adaptation that sets the DFE while the symbols flow.
#. :doc:`Clock recovery and jitter </auto_examples/tutorials/plot_tutorial_4_clock_recovery>`: a bang-bang loop on the NRZ reference
   link, its lock and the jitter it leaves in each engine, its jitter transfer and its jitter tolerance.
#. :doc:`An optical link </auto_examples/tutorials/plot_tutorial_5_optical_link>`: a laser, a modulator, fiber and a photodiode, why
   the statistical engine takes such a link by its symbol patterns, how much light the receiver needs, and TDECQ.
#. :doc:`Judging a PMD </auto_examples/tutorials/plot_tutorial_6_judging_a_pmd>`: a PMD's requirements as data, the builders that
   judge them, a builder that refuses, and the compliance report of a transmitter that passes and of one that fails.
#. :doc:`Your own design </auto_examples/tutorials/plot_tutorial_7_your_design>`: a design profile over a standard's, names and not
   knobs, and a sweep of one design value to find how much of it the design can carry.

.. toctree::
   :hidden:
   :maxdepth: 1

   /auto_examples/tutorials/plot_tutorial_1_reference_link
   /auto_examples/tutorials/plot_tutorial_2_blocks_two_engines
   /auto_examples/tutorials/plot_tutorial_3_inside_time_domain
   /auto_examples/tutorials/plot_tutorial_4_clock_recovery
   /auto_examples/tutorials/plot_tutorial_5_optical_link
   /auto_examples/tutorials/plot_tutorial_6_judging_a_pmd
   /auto_examples/tutorials/plot_tutorial_7_your_design
