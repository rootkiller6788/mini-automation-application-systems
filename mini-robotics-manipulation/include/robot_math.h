#ifndef ROBOT_MATH_H
#define ROBOT_MATH_H
#include "robot_types.h"

/* Vec3 operations */
Vec3 vec3_add(Vec3 a, Vec3 b);
Vec3 vec3_sub(Vec3 a, Vec3 b);
Vec3 vec3_scale(Vec3 v, double s);
double vec3_dot(Vec3 a, Vec3 b);
Vec3 vec3_cross(Vec3 a, Vec3 b);
double vec3_norm(Vec3 v);
Vec3 vec3_normalize(Vec3 v);
Vec3 vec3_lerp(Vec3 a, Vec3 b, double t);
double vec3_distance(Vec3 a, Vec3 b);

/* Mat33 operations */
void mat33_zero(Mat33 *M);
void mat33_identity(Mat33 *M);
Mat33 mat33_multiply(Mat33 A, Mat33 B);
Vec3 mat33_vec3_multiply(Mat33 M, Vec3 v);
Mat33 mat33_transpose(Mat33 A);
double mat33_determinant(Mat33 M);
int mat33_inverse(Mat33 A, Mat33 *A_inv);
Mat33 mat33_skew(Vec3 v);
Mat33 mat33_add(Mat33 A, Mat33 B);
Mat33 mat33_scale(Mat33 A, double s);

/* Mat44 operations */
void mat44_identity(Mat44 *T);
Mat44 mat44_multiply(Mat44 A, Mat44 B);
Vec3 mat44_transform_point(Mat44 T, Vec3 p);
int mat44_inverse(Mat44 T, Mat44 *T_inv);
Mat33 mat44_get_rotation(Mat44 T);
Vec3 mat44_get_translation(Mat44 T);
Mat44 mat44_from_rt(Mat33 R, Vec3 p);

/* Rotation conversions */
Mat33 rotation_from_axis_angle(AxisAngle aa);
AxisAngle rotation_to_axis_angle(Mat33 R);
Mat33 rotation_from_euler(EulerAngles ea);
int rotation_to_euler(Mat33 R, EulerAngles *ea);

/* Quaternion operations */
Quaternion quat_identity(void);
Quaternion quat_from_axis_angle(AxisAngle aa);
Quaternion quat_multiply(Quaternion q1, Quaternion q2);
Quaternion quat_conjugate(Quaternion q);
double quat_norm(Quaternion q);
Quaternion quat_normalize(Quaternion q);
Mat33 quat_to_rotation_matrix(Quaternion q);
Quaternion rotation_to_quat(Mat33 R);
Vec3 quat_rotate_vector(Quaternion q, Vec3 v);
Quaternion quat_slerp(Quaternion q0, Quaternion q1, double t);

/* Linear system solvers */
int cholesky_decompose(const double A[12][12], int n, double L[12][12]);
void forward_substitution(const double L[12][12], int n, const double b[12], double y[12]);
void back_substitution(const double U[12][12], int n, const double y[12], double x[12]);
int solve_cholesky(const double A[12][12], int n, const double b[12], double x[12]);
int solve_linear_system(const double A[12][12], int n, const double b[12], double x[12]);
void symmetric_eigenvalues_3x3(const double M[3][3], double e[3]);

/* Numerical utilities */
double sign_func(double x);
double clamp_func(double x, double mn, double mx);
double wrap_angle(double angle);
void mat44_print(const char *label, Mat44 T);
void vec3_print(const char *label, Vec3 v);

#endif
