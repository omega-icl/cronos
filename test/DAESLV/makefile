PATH_CRONOS = $(shell cd ../.. ; pwd)

# Compilation options
include $(PATH_CRONOS)/src/makeoptions.mk

#####

all: DAESLV_test1 DAESLV_test2 DAESLV_switched DAESLV_jacobian DAESLV_inputs DAESLV_outputs DAESLV_restart DAESLV_hidden DAESLV_icseed DAESLV_trans DAESLV_icsens DAESLV_fsens DAESLV_asens DAESLV_asensmulti DAESLV_jypprobe DAESLV_fdiff DAESLV_ffdae DAESLV_record DAESLV_eqnrole DAESLV_threads DAESLV_dummy DAESLV_reduction DAESLV_scaling DAESLV_mol DAESLV_molpeel DAESLV_molsetup DAESLV_molbench DAESLV_molgate DAESLV_molpde DAESLV_quadacc DAESLV_molsens DAESLV_moltime DAESLV_molpsa DAESLV_molindex DAESLV_molsat DAESLV_kinls DAESLV_sides DAESLV_molburger DAESLV_molburger_move DAESLV_molburger_elem DAESLV_molmass DAESLV_molnatural DAESLV_molmove DAESLV_molburger_mesh DAESLV_icblocks DAESLV_registry DAESLV_setmodel DAESLV_molcycle DAESLV_quadeval

DAESLV_test1 : DAESLV_test1.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_test2 : DAESLV_test2.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_switched : DAESLV_switched.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_jacobian : DAESLV_jacobian.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_inputs : DAESLV_inputs.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_outputs : DAESLV_outputs.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_restart : DAESLV_restart.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_hidden : DAESLV_hidden.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_icseed : DAESLV_icseed.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_trans : DAESLV_trans.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_icsens : DAESLV_icsens.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_fsens : DAESLV_fsens.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_asens : DAESLV_asens.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_asensmulti : DAESLV_asensmulti.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_jypprobe : DAESLV_jypprobe.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_fdiff : DAESLV_fdiff.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_ffdae : DAESLV_ffdae.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_record : DAESLV_record.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_eqnrole : DAESLV_eqnrole.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_threads : DAESLV_threads.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_dummy : DAESLV_dummy.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_reduction : DAESLV_reduction.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_scaling : DAESLV_scaling.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_mol : DAESLV_mol.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molpeel : DAESLV_molpeel.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molsetup : DAESLV_molsetup.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molbench : DAESLV_molbench.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molgate : DAESLV_molgate.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molpde : DAESLV_molpde.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_quadacc : DAESLV_quadacc.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_quadeval : DAESLV_quadeval.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molsens : DAESLV_molsens.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_moltime : DAESLV_moltime.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molindex : DAESLV_molindex.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molsat : DAESLV_molsat.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_kinls : DAESLV_kinls.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_sides : DAESLV_sides.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molburger : DAESLV_molburger.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molburger_move : DAESLV_molburger_move.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molburger_elem : DAESLV_molburger_elem.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molmass : DAESLV_molmass.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molnatural : DAESLV_molnatural.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molmove : DAESLV_molmove.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molpsa : DAESLV_molpsa.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molburger_mesh : DAESLV_molburger_mesh.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_icblocks : DAESLV_icblocks.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_registry : DAESLV_registry.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_setmodel : DAESLV_setmodel.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

DAESLV_molcycle : DAESLV_molcycle.o
	$(LINK) $(FLAG_LINK) -o $@ $< $(LIB_CRONOS) $(LIB_DEP)

%.o : %.cpp
	$(CPP) -c $(FLAG_CPP) $(FLAG_CRONOS) $(INC_CRONOS) $(INC_DEP) $< -o $@

#####

clean :
	rm -f DAESLV_test1 DAESLV_test2 DAESLV_switched DAESLV_jacobian DAESLV_inputs DAESLV_outputs DAESLV_restart DAESLV_hidden DAESLV_icseed DAESLV_trans DAESLV_icsens DAESLV_fsens DAESLV_asens DAESLV_asensmulti DAESLV_jypprobe DAESLV_fdiff DAESLV_ffdae DAESLV_record DAESLV_eqnrole DAESLV_threads DAESLV_dummy DAESLV_reduction DAESLV_scaling DAESLV_mol DAESLV_molpeel DAESLV_molsetup DAESLV_molbench DAESLV_molgate DAESLV_molpde DAESLV_quadacc DAESLV_molsens DAESLV_moltime DAESLV_molpsa DAESLV_molindex DAESLV_molsat DAESLV_kinls DAESLV_sides DAESLV_molburger DAESLV_molburger_move DAESLV_molburger_elem DAESLV_molmass DAESLV_molnatural DAESLV_molmove DAESLV_molburger_mesh DAESLV_icblocks DAESLV_registry DAESLV_setmodel DAESLV_molcycle DAESLV_quadeval
	rm -f *.o *.out *.dat *.eps *.dot *.png *.lp *.gp *.log *~
