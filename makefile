VERS:= v501

CC := gcc
LN := gcc
RM := rm 

SRC_DIR := ./src
OBJ_DIR := ./obj
BIN_DIR := ./bin_$(VERS)

CFLAGS := -DCOMPILE_DATE=`date +"%Y%b%d"` -DCOMPILE_TIME=`date +"%H:%M:%S"` -DCOMPILE_VERS=$(VERS) -m64 -I ./ -static -O4

CFLAGS_deconv := -DDYNAMIC_LIB="args_deconv" $(CFLAGS)
CFLAGS_ist := -DDYNAMIC_LIB="args_ist" $(CFLAGS)
CFLAGS_hmsShape := -DDYNAMIC_LIB="args_hmsShape" $(CFLAGS)
CFLAGS_PGSselect := -DDYNAMIC_LIB="args_PGSselect" $(CFLAGS)
CFLAGS_phf2phf := -DDYNAMIC_LIB="args_phf2phf" $(CFLAGS)
CFLAGS_phf2pipe := -DDYNAMIC_LIB="args_phf2pipe" $(CFLAGS)
CFLAGS_phfReduce := -DDYNAMIC_LIB="args_phfReduce" $(CFLAGS)
CFLAGS_pipe2phf := -DDYNAMIC_LIB="args_pipe2phf" $(CFLAGS)
CFLAGS_pipe2pipe := -DDYNAMIC_LIB="args_pipe2pipe" $(CFLAGS)

LDFLAGS := -lfftw3 -lm 

deconv_OBJS := $(addprefix $(OBJ_DIR)/, args_deconv.o util.o fdatafill3D.o fdatafill.o sampling.o readheader_util.o readheader_pipe2pipe.o readheader_phf2phf.o readphf.o readpipe.o read_directpipe.o writephf.o writepipe.o fft_util.o fft_full.o fft_partialI.o istLoop.o deconv.o )

hmsIST_OBJS := $(addprefix $(OBJ_DIR)/, args_ist.o util.o fdatafill3D.o fdatafill.o readheader_util.o readheader_phf2pipe.o readheader_phf2phf.o readheader_pipe2phf.o readheader_pipe2pipe.o sampling.o readphf.o readphfDirect.o readpipe.o read_directpipe.o writephf.o writepipe.o istLoop.o fft_util.o fft_full.o fft_partialI.o hmsIST.o )

hmsShape_OBJS := $(addprefix $(OBJ_DIR)/, args_hmsShape.o util.o fdatafill.o readheader_util.o readheader_shape.o readShape.o hmsShape.o  )

PGSselect_OBJS := $(addprefix $(OBJ_DIR)/, args_PGSselect.o util.o OneDtable.o TwoDtable.o poisson.o PGSselect.o  )

phf2phf_OBJS := $(addprefix $(OBJ_DIR)/, args_phf2phf.o util.o fdatafill.o readheader_util.o readheader_phf2phf.o sampling.o readphf.o writephf.o phf2phf.o )

phf2pipe_OBJS := $(addprefix $(OBJ_DIR)/, args_phf2pipe.o util.o fdatafill.o readheader_util.o readheader_phf2pipe.o readheader_pipe2pipe.o sampling.o readphf.o writepipe.o phf2pipe.o )

phfReduce_OBJS := $(addprefix $(OBJ_DIR)/, args_phfReduce.o fft_util.o util.o fdatafill.o readheader_util.o readheader_pipe2pipe.o readheader_phf2phf.o sampling.o readphf.o readpipe.o writephf.o writepipe.o phfReduce.o )

pipe2phf_OBJS:= $(addprefix $(OBJ_DIR)/, args_pipe2phf.o util.o fdatafill.o readheader_util.o readheader_pipe2phf.o sampling.o readpipe.o writephf.o pipe2phf.o )

pipe2pipe_OBJS:= $(addprefix $(OBJ_DIR)/, args_pipe2pipe.o util.o fdatafill.o readheader_util.o readheader_pipe2pipe.o sampling.o  readpipe.o writepipe.o pipe2pipe.o )

all: $(BIN_DIR)/hmsIST $(BIN_DIR)/hmsShape $(BIN_DIR)/PGSselect $(BIN_DIR)/phf2phf $(BIN_DIR)/phf2pipe $(BIN_DIR)/phfReduce $(BIN_DIR)/pipe2phf $(BIN_DIR)/pipe2pipe $(BIN_DIR)/deconv


$(BIN_DIR)/deconv: $(deconv_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_deconv) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/hmsIST: $(hmsIST_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_ist) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/hmsShape: $(hmsShape_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_hmsShape) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/PGSselect: $(PGSselect_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_PGSselect) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/phf2phf: $(phf2phf_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_phf2phf) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/phf2pipe: $(phf2pipe_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_phf2pipe) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/phfReduce: $(phfReduce_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_phfReduce) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/pipe2phf: $(pipe2phf_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_pipe2phf) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 

$(BIN_DIR)/pipe2pipe: $(pipe2pipe_OBJS)
	mkdir -p $(BIN_DIR)
	$(CC) $(CFLAGS_pipe2pipe) -c -o $(OBJ_DIR)/args.o $(SRC_DIR)/args.c
	$(LN) $(OBJ_DIR)/args.o -o $@ $^ $(LDFLAGS) 



$(OBJ_DIR)/args_deconv.o: $(SRC_DIR)/args_deconv.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/args_ist.o: $(SRC_DIR)/args_ist.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/args_hmsShape.o: $(SRC_DIR)/args_hmsShape.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	

$(OBJ_DIR)/args_PGSselect.o: $(SRC_DIR)/args_PGSselect.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	
	
$(OBJ_DIR)/args_phf2phf.o: $(SRC_DIR)/args_phf2phf.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	
	
$(OBJ_DIR)/args_phf2pipe.o: $(SRC_DIR)/args_phf2pipe.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	
	
$(OBJ_DIR)/args_phfReduce.o: $(SRC_DIR)/args_phfReduce.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	
	
$(OBJ_DIR)/args_pipe2phf.o: $(SRC_DIR)/args_pipe2phf.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	
	
$(OBJ_DIR)/args_pipe2pipe.o: $(SRC_DIR)/args_pipe2pipe.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	
	


$(OBJ_DIR)/util.o: $(SRC_DIR)/util.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/fdatafill3D.o: $(SRC_DIR)/fdatafill3D.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/fdatafill.o: $(SRC_DIR)/fdatafill.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/readheader_util.o: $(SRC_DIR)/readheader_util.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
      
$(OBJ_DIR)/readheader_phf2pipe.o: $(SRC_DIR)/readheader_phf2pipe.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/readheader_phf2phf.o: $(SRC_DIR)/readheader_phf2phf.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
      
$(OBJ_DIR)/readheader_pipe2phf.o: $(SRC_DIR)/readheader_pipe2phf.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/readheader_pipe2pipe.o: $(SRC_DIR)/readheader_pipe2pipe.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/readheader_shape.o: $(SRC_DIR)/readheader_shape.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/sampling.o: $(SRC_DIR)/sampling.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/readphf.o: $(SRC_DIR)/readphf.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/readphfDirect.o: $(SRC_DIR)/readphfDirect.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
       
$(OBJ_DIR)/readpipe.o: $(SRC_DIR)/readpipe.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/read_directpipe.o: $(SRC_DIR)/read_directpipe.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/readShape.o: $(SRC_DIR)/readShape.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
       
$(OBJ_DIR)/writephf.o: $(SRC_DIR)/writephf.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
       
$(OBJ_DIR)/writepipe.o: $(SRC_DIR)/writepipe.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
       
$(OBJ_DIR)/istLoop.o: $(SRC_DIR)/istLoop.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/fft_util.o: $(SRC_DIR)/fft_util.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/fft_full.o: $(SRC_DIR)/fft_full.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/fft_partialI.o: $(SRC_DIR)/fft_partialI.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
	
$(OBJ_DIR)/OneDtable.o: $(SRC_DIR)/OneDtable.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/TwoDtable.o: $(SRC_DIR)/TwoDtable.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<
       
$(OBJ_DIR)/poisson.o: $(SRC_DIR)/poisson.c
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<


      
$(OBJ_DIR)/deconv.o: $(SRC_DIR)/deconv.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/hmsIST.o: $(SRC_DIR)/hmsIST.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/hmsShape.o: $(SRC_DIR)/hmsShape.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<	

$(OBJ_DIR)/PGSselect.o: $(SRC_DIR)/PGSselect.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/phf2phf.o: $(SRC_DIR)/phf2phf.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/phf2pipe.o: $(SRC_DIR)/phf2pipe.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/phfReduce.o: $(SRC_DIR)/phfReduce.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/pipe2phf.o: $(SRC_DIR)/pipe2phf.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<

$(OBJ_DIR)/pipe2pipe.o: $(SRC_DIR)/pipe2pipe.c 
	mkdir -p $(OBJ_DIR)
	$(CC) $(CFLAGS) -c -o $@ $<




clean:


