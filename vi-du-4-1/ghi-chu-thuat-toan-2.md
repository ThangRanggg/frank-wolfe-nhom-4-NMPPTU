# Ví dụ 4.1 · Thuật toán Frank–Wolfe tăng cường hướng 


**Tóm tắt** Tại điểm hiện tại $u_k$, thuật toán tìm đỉnh $z_k$ như Thuật toán 1 và đo xem hướng Frank–Wolfe $p_k^{FW}=z_k-u_k$ thẳng hàng đến đâu với $-G(u_k)$. Nếu độ thẳng hàng đủ tốt, nó đi tiếp như Thuật toán 1. Nếu kém, nó chạy vòng lặp trong **Truy đuổi hướng**: cộng dần vài hướng lấy từ các đỉnh của $U$ để dựng một hướng mới bám sát $-G(u_k)$ hơn. Sau đó nó đi một đoạn theo hướng này để thăm dò tại $v_k$, tính $G(v_k)$, hiệu chỉnh từ $u_k$ và chiếu về miền khả thi để được $u_{k+1}$.

## Bài toán và dữ liệu chạy

Bài toán, dữ liệu và nghiệm tham chiếu giống hệt Thuật toán 1:

$$
U=[-1,1]^2,\qquad G(u)=Mu,\qquad
M=\begin{pmatrix}0.001&-40\\40&0.001\end{pmatrix},\qquad
u_0=(0.95,0.80),\qquad u^*=(0,0).
$$

Chọn $\gamma_k=1$, $L=\|M\|_2$, tiêu chuẩn dừng $\|u_k-u^*\|\le10^{-9}$ với tối đa 400 vòng. Tham số riêng của Thuật toán 2: $K=5$ (số vòng lặp trong tối đa), $\tau=0.9$ (ngưỡng kích hoạt), $\delta=10^{-3}$ (ngưỡng cải thiện độ thẳng hàng). Bài báo không nêu giá trị $\delta$, giá trị này do nhóm tự chọn.

Độ thẳng hàng của một hướng $p\neq0$ với $-G(u_k)$ là

$$
h_k(p)=\frac{\langle -G(u_k),p\rangle}{\|G(u_k)\|\,\|p\|}\in[-1,1].
$$

## Bước 1 · Tìm đỉnh, hướng Frank–Wolfe và chỉ số thẳng hàng

Phần này giống Bước 1 của Thuật toán 1. Tại $u_0$, $G(u_0)=(-31.99905,38.0008)$, nên

$$
z_0=(1,-1),\qquad p_0^{FW}=(0.05,-1.80),\qquad d_0^{FW}=70.0013925.
$$

Thuật toán tính thêm **chỉ số thẳng hàng** $\rho_k=h_k(p_k^{FW})$. Ở đây $\|G(u_0)\|\approx49.678969$, $\|p_0^{FW}\|\approx1.800694$, nên

$$
\rho_0=\frac{d_0^{FW}}{\|G(u_0)\|\,\|p_0^{FW}\|}\approx0.782518<\tau=0.9 .
$$

Hướng Frank–Wolfe lệch khá nhiều so với $-G(u_0)$, nên thuật toán chuyển sang chế độ tăng cường. Nếu $\rho_k\ge\tau$ thì dùng luôn $p_k^{FW}$ và các bước sau đúng như Thuật toán 1.

~~~python
field = G(u)                     # Vectơ G(u_k)
z = np.where(field >= 0, lo, hi) # Đỉnh LMO, giống Thuật toán 1
p = z - u                        # Hướng Frank–Wolfe
gap = field @ (-p)               # d_k^FW
rho = gap / (norm(field) * norm(p))  # Chỉ số thẳng hàng h_k(p_FW)
~~~

## Bước 2 · Truy đuổi hướng (chỉ khi $\rho_k<\tau$)

Mục tiêu là dựng $\Delta_m$ xấp xỉ dần $-G(u_k)$. Khởi tạo $\Delta_0=0$ và phần dư $r_0=-G(u_k)$. Ở mỗi vòng trong $m$:

1. Lấy đỉnh $v_m\in\arg\max_{v\in U}\langle r_m,v\rangle$. Riêng $m=0$ dùng lại $v_0=z_k$ từ Bước 1, không tốn thêm LMO.
2. Chọn $c_m$ trong hai ứng viên: hướng tiến về đỉnh mới $v_m-u_k$ hoặc hướng thu nhỏ $-\Delta_m/\|\Delta_m\|$, ứng viên nào có $\langle r_m,c\rangle$ lớn hơn. Riêng $m=0$ chỉ có ứng viên đầu.
3. Cỡ bước trong $\lambda_m=\langle r_m,c_m\rangle/\|c_m\|^2$, rồi $\Delta_{m+1}=\Delta_m+\lambda_mc_m$ và $r_{m+1}=-G(u_k)-\Delta_{m+1}$.
4. Với $m\ge1$, nếu $h_k(\Delta_{m+1})-h_k(\Delta_m)<\delta$ thì thoát và giữ $\Delta_m$. Vòng lặp cũng dừng khi $m=K$.

Tại $u_0$, $r_0=(31.99905,-38.0008)$ và vòng lặp trong chạy như sau:

| $m$ | $v_m$ | $c_m$ | $\lambda_m$ | $h_0(\Delta_{m+1})$ | Cải thiện |
|---|---|---|---|---|---|
| 0 | $(1,-1)$ | $(0.05,-1.80)$ | $21.588710$ | $0.782518$ | — |
| 1 | $(1,1)$ | $(0.05,0.20)$ | $40.417797$ | $0.825636$ | $+0.043118\ge\delta$, nhận |
| 2 | $(1,-1)$ | $(0.05,-1.80)$ | $4.456241$ | $0.817106$ | $-0.008529<\delta$, **thoát** |

Ở $m=0$, $\Delta_1=\lambda_0p_0^{FW}$ cùng phương với $p_0^{FW}$ nên $h_0(\Delta_1)=\rho_0$. Ở $m=1$, phần dư $r_1\approx(30.9196,0.8589)$ nghiêng về phía đỉnh $v_1=(1,1)$, và việc cộng thêm hướng $(0.05,0.20)$ kéo $\Delta$ lại gần $-G(u_0)$ hơn. Ở $m=2$, đỉnh tốt nhất lại là $(1,-1)$, tức là quay về đúng hướng đã dùng, và độ thẳng hàng giảm nên vòng lặp thoát. Hướng giữ lại là $\Delta_2$, tức $m^*_0=2$:

$$
p_0^{Boost}=\Delta_2\approx(3.100325,-30.776119),\qquad
h_0(p_0^{Boost})\approx0.825636>\rho_0,
$$

$$
d_0^{Boost}=\langle -G(u_0),p_0^{Boost}\rangle\approx1268.7246.
$$

Chi phí tăng thêm ở bước này là 2 lần gọi LMO (ở $m=1$ và $m=2$). Với hình hộp mỗi lần chỉ tốn $O(n)$.

~~~python
Delta, r, m = np.zeros_like(u), -field, 0
while m < K:
    v = z if m == 0 else np.where(r > 0, hi, lo)  # argmax <r, v>
    if m == 0:
        c = v - u
    else:                                          # chọn giữa tiến và thu nhỏ
        c_toward, c_away = v - u, -Delta / norm(Delta)
        c = c_toward if r @ c_toward >= r @ c_away else c_away
    lam = (r @ c) / (c @ c)
    new = Delta + lam * c
    if m >= 1 and align(new) - align(Delta) < delta:
        break                                      # giữ Delta_m
    Delta, r, m = new, -field - new, m + 1
p, gap = Delta, field @ (-Delta)                   # p_Boost, d_Boost
~~~

Ở đây `align(p)` là $h_k(p)$ tính theo công thức ở đầu ghi chú.

## Bước 3 · Chọn cỡ bước để lấy điểm thăm dò

Công thức giống Thuật toán 1 nhưng thay $p_k$ bằng $p_k^{Boost}$ và $d_k$ bằng $d_k^{Boost}$:

$$
\theta_0^*=\frac{d_0^{Boost}}{2L\|p_0^{Boost}\|^2},\qquad
\hat\theta_0=\min(\bar\theta_0,\theta_0^*).
$$

Khác với Thuật toán 1, **cỡ bước biên $\bar\theta_k$ không còn bằng 1**. Hướng Frank–Wolfe luôn chạm đỉnh đúng ở $\theta=1$, còn $\Delta_m$ là tổ hợp nhiều hướng và không bị chuẩn hóa nên có thể chạm biên sớm hơn nhiều. Tại $u_0$, tọa độ đầu $0.95+3.100325\,\theta$ chạm $1$ ở $\theta\approx0.016127$, còn tọa độ sau chỉ chạm $-1$ ở $\theta\approx0.0585$. Do đó

$$
\bar\theta_0\approx0.016127,\qquad
\theta_0^*\approx0.016575,\qquad
\hat\theta_0=\bar\theta_0\approx0.016127,
$$

$$
v_0=u_0+\hat\theta_0p_0^{Boost}\approx(1,\,0.303663).
$$

Lần này biên quyết định cỡ bước (ở Thuật toán 1 là $\theta_0^*\approx0.269859$). Điểm thăm dò $v_0$ nằm đúng trên cạnh $u_1=1$ của hình hộp.

~~~python
theta = min(U.max_step(u, p), gap / (2 * L * (p @ p)))  # theta_bar có thể khác 1
v = u + theta * p
~~~

## Bước 4 · Tính delta, chọn gamma, rồi chiếu về hình hộp

Phần này giống Bước 3 của Thuật toán 1. Tại điểm thăm dò, $g_0=G(v_0)\approx(-12.145523,40.000304)$ với $\|g_0\|^2\approx1747.538024$, và

$$
\omega_0=\langle g_0,u_0-v_0\rangle\approx20.460904,\qquad
\delta_0=\frac{\omega_0}{\|g_0\|^2}\approx0.01170842 .
$$

So với Thuật toán 1 tại cùng $u_0$ (có $\omega_0\approx18.890261$), $\omega_0$ ở đây lớn hơn khoảng $8.3\%$. Đại lượng này quyết định mức giảm khoảng cách đến nghiệm ở mỗi bước, vì từ bất đẳng thức kiểu Fejér, $\|u_{k+1}-u^*\|^2\le\|u_k-u^*\|^2-\gamma_k(2-\gamma_k)\,\omega_k^2/\|g_k\|^2$.

Với $\gamma_0=1$, điểm hiệu chỉnh là $w_0=u_0-\delta_0g_0\approx(1.092205,0.331660)$. Phép chiếu về $U$ đưa $1.092205$ về $1$, nên $u_1\approx(1,0.331660)$. (Thuật toán 1 cho $u_1\approx(1,0.356975)$.)

~~~python
g = G(v)
delta_k = (g @ (u - v)) / (g @ g)
u_next = np.clip(u - gamma * delta_k * g, lo, hi)
~~~

Sau đó lặp lại các bước từ $u_1$. Ở mỗi vòng, thuật toán kiểm tra lại $\rho_k$ và chỉ tăng cường khi $\rho_k<\tau$.

## Kết quả thực nghiệm

Notebook đạt ngưỡng sau **198 bước** (Thuật toán 1: 256 bước), sai số $\|u_k-u^*\|\approx9.71\times10^{-10}$. Số bước giảm khoảng $22.7\%$.

![So sánh hai thuật toán trên Ví dụ 4.1](So_sanh_2_thuat_toan.png)

| | Số bước | $h_k$ trung bình | $h_k$ nhỏ nhất | Số bước có tăng cường |
|---|---|---|---|---|
| Thuật toán 1 | 256 | 0.875 | 0.535 | 0 |
| Thuật toán 2 | 198 | 0.977 | 0.826 | 86 |

Ở bảng trên, $h_k$ là độ thẳng hàng của hướng thực sự được dùng ở bước $k$ (hướng Frank–Wolfe với Thuật toán 1, và $p_k^{Boost}$ hoặc $p_k^{FW}$ với Thuật toán 2).

- **Quỹ đạo.** Cả hai đều xoắn ốc vào $u^*=0$ vì phần quay $40$ của $M$ lấn át phần đơn điệu $10^{-3}$. Quỹ đạo của Thuật toán 2 co vào tâm gọn hơn.
- **Độ thẳng hàng.** Hướng Frank–Wolfe của Thuật toán 1 dao động theo chu kỳ giữa khoảng $0.71$ và $1$, có những bước lệch rất nhiều so với $-G(u_k)$. Đó là hiện tượng zíc-zắc. Thuật toán 2 chỉ tăng cường khi $\rho_k<0.9$, nên hướng thực dùng luôn từ $0.826$ trở lên và phần lớn gần $1$.
- **Sai số.** Cả hai giảm tuyến tính trên thang log, nhưng đường của Thuật toán 2 dốc hơn, tức hệ số co mỗi bước tốt hơn. Tốc độ vẫn là tuyến tính, không đổi bậc.
- **Nhạy với tham số.** Trong các thử nghiệm với $K\in\{2,5,10\}$ và $\delta\in\{10^{-4},10^{-3},10^{-2},10^{-1}\}$, số bước vẫn là 198. Hầu hết các bước tăng cường kết thúc ở $m^*=2$ vì sau hai hướng, đỉnh tiếp theo không cải thiện độ thẳng hàng nữa (như ở bảng trên). Khi $\delta=0.5$, vòng lặp trong luôn thoát ngay ở $m=1$, hướng dùng cùng phương với hướng Frank–Wolfe nên số bước quay về 256, bằng Thuật toán 1.
