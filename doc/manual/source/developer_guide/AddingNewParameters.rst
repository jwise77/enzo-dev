.. _AddingNewParameters:

Adding a new parameter to Enzo
==============================

If your parameter is only used for a problem initialization, this
page is not relevant for you. You should just read it in during
``ProblemInitialize.C`` where ``Problem`` is replaced by the name of
the problem type.

If you're extending Enzo for any reason, you'll probably need to
add a new switch or parameter to the code. Currently, this page
describes the simplest, most brute force method. There are four
files you'll need to edit to make this happen.


-  ``global_data.h`` holds all the global data. It's included in
   almost all Enzo files. Your parameter should be added like this:
   
   .. code-block:: c

       EXTERN Eint MyInt;
       EXTERN Real MyFloat;

   EXTERN is a macro that either maps to extern if ``DEFINE_STORAGE`` is
   not defined, or nothing if ``DEFINE_STORAGE`` is defined. ``DEFINE_STORAGE`` is
   defined in ``enzo.C`` before the inclusion of ``global_data.h``, and
   undefined after.


-  ``SetDefaultGlobalValues.C`` sets the default global values. Set
   your value here.


-  ``ReadParameterFile.C`` reads the parameter file using the type-safe
   helpers in ``EnzoParamIO.h``:
   
   .. code-block:: c

        ret += enzo::read_param(line, "MyFloat", MyFloat);
        ret += enzo::read_param(line, "MyInt", MyInteger);

   See :ref:`FloatIsDouble` for details on ``Real``, ``Coord``/``FLOAT``,
   ``Eint``, and ``PINT``.
   The ``ret +=`` controls whether the line has been read, or if Enzo
   should issue a warning about the line.


-  ``WriteParameterFile.C`` writes the restart parameter file.
   Somewhere before the end of the routine, add:
   
   .. code-block:: c

         enzo::write_param(fptr, "MyFloat", MyFloat);
         enzo::write_param(fptr, "MyInt", MyInt);

For testing purposes you can verify that your new parameter is being correctly read in by 
adding a line like this at the bottom of ``ReadParameterFile.C``:

.. code-block:: c

      enzo::print(stdout, "MyFloat {} MyInt {}\n", MyFloat, MyInt);
      return SUCCESS;
    }

