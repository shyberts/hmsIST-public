#ifndef	 _readheader_phf2pipe_H
#define	 _readheader_phf2pipe_H	1

void	read_phf2pipe_2D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, const arg_t *a );
void	read_phf2pipe_direct_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, FILE *res_fp, param_t *Param, const arg_t *a );
void	read_phf2pipe_3D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, const arg_t *a );
void	read_phf2pipe_4D_header( float *fdata, int* N_init, int* N_iter, FILE *out_fp, const arg_t *a );
#endif	 /* _readheader_phf2pipe_H */
