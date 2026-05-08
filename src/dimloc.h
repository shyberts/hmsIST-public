/***/
/* dimloc.h: useful definitions for array locations
/*           associated with dimensions of ND-data.
/***/

#ifndef __dimloc_h

#define __dimloc_h

static char axisLettersUC[] = "XYZABC";
static char axisLettersLC[] = "xyzabc";

/***/
/* The following codes are used to refer to dimension-specific information
/* stored in elements of an array:
/***/

#define  XLOC        0
#define  YLOC        1
#define  ZLOC        2
#define  ALOC        3
#define  BLOC        4
#define  MAXDIM      5

/***/
/* The following codes are used to refer to the dimensions of the data;
/* the "CUR" and "ABS" codes are guaranteed to be 1,2,3 etc.
/***/

#define BAD_DIM   -666
#define NULL_DIM     0
#define CUR_XDIM     1   
#define CUR_YDIM     2
#define CUR_ZDIM     3
#define CUR_ADIM     4
#define CUR_BDIM     5

#define ABS_XDIM    -1
#define ABS_YDIM    -2
#define ABS_ZDIM    -3
#define ABS_ADIM    -4
#define ABS_BDIM    -5

#define CUR_HDIM     9
#define CUR_VDIM    10

/***/
/* Definitions for locations of Real and Imaginary Channels in ND Data Lists:
/***/

#ifdef USE_CHAN_DEFS

#define R_CHAN       0
#define I_CHAN       1

#define RR_CHAN      0
#define IR_CHAN      1
#define RI_CHAN      2
#define II_CHAN      3

#define RRR_CHAN     0
#define IRR_CHAN     1
#define RIR_CHAN     2
#define IIR_CHAN     3
#define RRI_CHAN     4
#define IRI_CHAN     5
#define RII_CHAN     6
#define III_CHAN     7

#define RRRRR_CHAN    0
#define IRRRR_CHAN    1
#define RIRRR_CHAN    2
#define IIRRR_CHAN    3
#define RRIRR_CHAN    4
#define IRIRR_CHAN    5
#define RIIRR_CHAN    6
#define IIIRR_CHAN    7
#define RRRIR_CHAN    8
#define IRRIR_CHAN    9
#define RIRIR_CHAN   10
#define IIRIR_CHAN   11
#define RRIIR_CHAN   12
#define IRIIR_CHAN   13
#define RIIIR_CHAN   14
#define IIIIR_CHAN   15
#define RRRRI_CHAN   16
#define IRRRI_CHAN   17
#define RIRRI_CHAN   18
#define IIRRI_CHAN   19
#define RRIRI_CHAN   20
#define IRIRI_CHAN   21
#define RIIRI_CHAN   22
#define IIIRI_CHAN   23
#define RRRII_CHAN   24
#define IRRII_CHAN   25
#define RIRII_CHAN   26
#define IIRII_CHAN   27
#define RRIII_CHAN   28
#define IRIII_CHAN   29
#define RIIII_CHAN   30
#define IIIII_CHAN   31

#define MAXCHAN     32           /* Maximum Real/Imaginary Channels.         */

#endif

#endif /* __dimloc_h */
