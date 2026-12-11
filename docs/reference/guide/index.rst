User guide
==========

LinkElf is a high-speed link simulator for IEEE 802.3 links at 100 Gb/s and 200 Gb/s per lane, electrical and optical, with
statistical and time-domain analysis on one description of a link. A link is built from blocks, configured by profiles (the
standards and a design, as data), and run by one of two engines: a statistical engine, which gives the distribution of the noise and
interference at the slicer and from it the bathtub, the eye and the error ratio at any target, and a time-domain engine, which runs
symbols through the blocks, closes their loops and counts errors. The statistical engine is benchmarked against the IEEE 802.3 COM
reference code (:doc:`/introduction`). Builders judge a PMD's requirements, and a compliance report gathers them into one verdict.

These pages are the way in to a task; the :doc:`introduction </introduction>` and the :doc:`tutorials </tutorials/index>` come
before them, for the ideas. The first two say how to install and what the main objects are; each of the others is one workflow,
with its code in a gallery example that runs when this manual is built, and links to the function pages and examples that go
deeper.

.. toctree::
   :maxdepth: 1

   install
   objects
   sheet_link
   block_link
   nrz_link
   nrz_optical_link
   pam4_pluggable
   judge_pmd
   optical_link
   mcp_server
