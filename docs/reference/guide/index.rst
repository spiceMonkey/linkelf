User guide
==========

LinkElf is a high-speed link simulator for electrical and optical serial links, with
statistical and time-domain analysis on one description of a link. A link is built from blocks, configured by profiles (the
standards and a design, as data), and run by one of two engines: a statistical engine, which gives the distribution of the noise and
interference at the slicer and from it the bathtub, the eye and the error ratio at any target, and a time-domain engine, which runs
symbols through the blocks, closes their loops and counts errors. The statistical engine judges links whose curves are all linear;
every link with a curve that is not, an optical link among them, runs in the time domain (:doc:`time_domain`). The statistical engine
is benchmarked against the IEEE 802.3 COM reference code (:doc:`/introduction`). Builders judge a PMD's requirements, and a
compliance report gathers them into one verdict.

These pages are the way in to a task; the :doc:`introduction </introduction>` and the :doc:`tutorials </tutorials/index>` come
before them, for the ideas. The first two say how to install and what the main objects are, and one says how the time domain runs a
link; each of the others is one workflow, with its code in a gallery example that runs when this manual is built, and links to the
function pages and examples that go deeper. The last says how LinkElf warns, and how to filter its warnings and their colour on a terminal.

.. toctree::
   :maxdepth: 1

   install
   objects
   sheet_link
   block_link
   time_domain
   nrz_link
   nrz_optical_link
   pam4_pluggable
   siph_pluggable
   mrm_cpo_link
   vcsel_lane
   micro_led_lane
   sparameter_sections
   clock_sources
   receiver_clock
   jitter
   laser_noise
   tia_circuit
   ctle_circuit
   device_tables
   judge_pmd
   optical_link
   mcp_server
   warnings
