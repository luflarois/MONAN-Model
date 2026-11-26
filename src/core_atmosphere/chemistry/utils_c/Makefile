.SUFFIXES: .c .o

all: solv 

OBJS =  spAllocate.o \
		spBuild.o \
		spFactor.o \
		spUtils.o \
		spOutput.o \
		spSolve.o \
		spTest.o \
		spFortran.o

solv: $(OBJS)
	ar -ru lib_solver.a $(OBJS)

# Dependência explícita (opcional, pois o make já infere pelo nome)


# Regra para compilar .c em .o
# Sparse 1.3 is K&R-style C: since GCC 14 implicit int/implicit function declarations are errors,
# so compile it as GNU C89 (also accepted by clang-based compilers such as icx and Cray cc).
SPARSE_CSTD ?= -std=gnu89

.c.o:
	$(CC_SERIAL) $(CFLAGS) $(SPARSE_CSTD) -c $< $(CINCLUDES) -I./

clean:
	$(RM) *.o *.mod *.i *.a