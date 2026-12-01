# Ví dụ 4.3 · Thuật toán Frank–Wolfe tăng cường hướng


**Tóm tắt** Tại điểm hiện tại $u_k$, thuật toán tìm đỉnh $z_k$ như Thuật toán 1 và đo xem hướng Frank–Wolfe $p_k^{FW}=z_k-u_k$ thẳng hàng đến đâu với $-G(u_k)$. Nếu độ thẳng hàng $\rho_k\ge\tau$ thì đi tiếp như Thuật toán 1. Nếu $\rho_k<\tau$, thuật toán chạy vòng lặp trong **Truy đuổi hướng**: cộng dần tối đa $K$ hướng lấy từ các đỉnh của $U$ để dựng hướng bám sát $-G(u_k)$ hơn. Sau đó nó thăm dò, hiệu chỉnh và chiếu như Thuật toán 1.

## Bài toán và dữ liệu chạy

Bài toán giống hệt ghi chú Thuật toán 1 của Ví dụ 4.3: $U=[0,1]^n$, $G(u)=Mu+q$ với $M=NN^\top+S+D$ chuẩn hóa sao cho $\|M\|_2=L=10$, $n=1000$, $u^*=(0.5,\dots,0.5)^\top$, $u_0=(1,\dots,1)^\top$ với $\|u_0-u^*\|\approx15.811388$. Chọn $\gamma_k=1$, dừng khi $\|u_k-u^*\|\le10^{-5}$, tối đa 500 000 vòng. Tham số riêng: $K=5$, $\tau=0.9$ (đúng như bài báo) và $\delta=10^{-3}$ (bài báo không nêu, nhóm tự chọn).

Độ thẳng hàng của hướng $p\ne0$ với $-G(u_k)$ là $h_k(p)=\dfrac{\langle-G(u_k),p\rangle}{\|G(u_k)\|\,\|p\|}$.

## Bước 1 · Tìm đỉnh, hướng Frank–Wolfe và chỉ số thẳng hàng

Phần này giống Bước 1 của Thuật toán 1. Tại $u_0$: $\|G(u_0)\|\approx56.707033$, đỉnh $z_0$ đưa $851$ tọa độ về $0$ và giữ $149$ tọa độ ở $1$, $\|p_0^{FW}\|^2=851$, $d_0^{FW}\approx1372.5375$. Chỉ số thẳng hàng

$$
\rho_0=h_0(p_0^{FW})=\frac{d_0^{FW}}{\|G(u_0)\|\,\|p_0^{FW}\|}\approx0.829703<\tau=0.9 ,
$$

nên thuật toán chuyển sang chế độ tăng cường.

~~~python
field = G(u)
z = U.lmo(field)
p = z - u
gap = field @ (-p)
rho = gap / (norm(field) * norm(p))   # Chỉ số thẳng hàng h_k(p_FW)
~~~

## Bước 2 · Truy đuổi hướng (chỉ khi $\rho_k<\tau$)

Khởi tạo $\Delta_0=0$, phần dư $r_0=-G(u_k)$. Ở mỗi vòng trong $m$:

1. Lấy đỉnh $v_m\in\arg\max_{v\in U}\langle r_m,v\rangle$ (riêng $m=0$ dùng lại $v_0=z_k$).
2. Chọn $c_m$ trong hai ứng viên: hướng tiến về đỉnh mới $v_m-u_k$ hoặc hướng thu nhỏ $-\Delta_m/\|\Delta_m\|$, ứng viên nào có $\langle r_m,c\rangle$ lớn hơn.
3. $\lambda_m=\langle r_m,c_m\rangle/\|c_m\|^2$, $\Delta_{m+1}=\Delta_m+\lambda_mc_m$, $r_{m+1}=-G(u_k)-\Delta_{m+1}$.
4. Với $m\ge1$, nếu $h_k(\Delta_{m+1})-h_k(\Delta_m)<\delta$ thì thoát và giữ $\Delta_m$. Vòng lặp cũng dừng khi $m=K$.

Tại $u_0$ (với $\|r_0\|=\|G(u_0)\|\approx56.707$):

| $m$ | Số tọa độ $v_m$ khác $u_0$ | Ứng viên được chọn | $\lambda_m$ | $h_0(\Delta_{m+1})$ | Cải thiện | $\|r_{m+1}\|$ |
|---|---|---|---|---|---|---|
| 0 | 851 | $z_0-u_0$ | $1.612853$ | $0.829703$ | — | $31.654$ |
| 1 | 389 | tiến ($352.49$ so với $\approx0$) | $0.906139$ | $0.902839$ | $+0.073137$, nhận | $26.126$ |
| 2 | 153 | tiến ($109.53$ so với $9.38$) | $0.715864$ | $0.929343$ | $+0.026503$, nhận | $24.580$ |
| 3 | 63 | tiến ($36.40$ so với $12.88$) | $0.577748$ | $0.939058$ | $+0.009716$, nhận | $24.148$ |
| 4 | 23 | **thu nhỏ** ($14.25$ so với $12.94$) | $14.253178$ | $0.939058$ | $\approx5.6\times10^{-16}<\delta$, **thoát** | — |

Ở $m=0$, $\Delta_1$ cùng phương với $p_0^{FW}$ nên $h_0(\Delta_1)=\rho_0$. Từ $m=1$, mỗi đỉnh mới chỉ khác $u_0$ ở số tọa độ giảm dần (389, 153, 63, 23), tức là các hướng được cộng thêm ngày càng "nhỏ" và chỉ chạm vào ít tọa độ. Ở $m=4$, ứng viên thu nhỏ thắng. Hướng này chỉ đổi độ dài của $\Delta$, không đổi phương, nên độ thẳng hàng không tăng và vòng lặp thoát. Kết quả là $m_0^*=4$ và

$$
p_0^{Boost}=\Delta_4,\qquad \|p_0^{Boost}\|\approx67.504,\qquad
h_0(p_0^{Boost})\approx0.939058>\rho_0,\qquad
d_0^{Boost}\approx3594.6916 .
$$

~~~python
Delta, r, m = np.zeros_like(u), -field, 0
while m < K:
    v = z if m == 0 else U.lmo(-r)                 # argmax <r, v>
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

Ở đây `align(p)` là $h_k(p)$.

## Bước 3 · Chọn cỡ bước để lấy điểm thăm dò

Công thức như Thuật toán 1 nhưng với $p_0^{Boost}$ và $d_0^{Boost}$. Cỡ bước biên $\bar\theta_0$ không còn bằng 1 vì $\Delta$ là tổ hợp nhiều đỉnh:

$$
\bar\theta_0\approx0.262288,\qquad
\theta_0^*=\frac{d_0^{Boost}}{2L\|p_0^{Boost}\|^2}\approx0.039443,\qquad
\hat\theta_0=\theta_0^*\approx0.039443 .
$$

Lần này $\theta_0^*$ (không phải biên) quyết định cỡ bước, giống Thuật toán 1.

~~~python
theta = min(U.max_step(u, p), gap / (2 * L * (p @ p)))  # theta_bar có thể khác 1
v = u + theta * p
~~~

## Bước 4 · Tính delta, chọn gamma, rồi chiếu về hình hộp

Tại điểm thăm dò, $\|g_0\|=\|G(v_0)\|\approx42.088025$, và

$$
\omega_0=\langle g_0,u_0-v_0\rangle\approx105.899766,\qquad
\delta_0=\frac{\omega_0}{\|g_0\|^2}\approx0.059783 .
$$

So với Thuật toán 1 tại cùng $u_0$ ($\omega_0\approx89.477771$), $\omega_0$ ở đây lớn hơn khoảng $18.4\%$. Với $\gamma_0=1$, phép chiếu về $[0,1]^n$ cắt **114** tọa độ, và $\|u_1-u^*\|\approx13.916675$ (Thuật toán 1: $14.369718$).

~~~python
g = G(v)
delta_k = (g @ (u - v)) / (g @ g)
u_next = np.clip(u - gamma * delta_k * g, lo, hi)
~~~

## Kết quả thực nghiệm

Thuật toán 2 đạt ngưỡng sau **17 831 bước**, mất khoảng **14.1 giây**, sai số cuối $9.996\times10^{-6}$. So với Thuật toán 1 (26 280 bước, 17.9 giây), số bước giảm khoảng $32\%$ và thời gian giảm khoảng $21\%$. Bài báo ghi 18 559 so với 26 984 bước, tỉ lệ $0.688$, rất gần $0.678$ ở đây.

![So sánh ba thuật toán trên Ví dụ 4.3](vd43_so_sanh.png)

Thống kê của vòng lặp trong trong lần chạy này:

| Đại lượng | Giá trị |
|---|---|
| Số bước có tăng cường | 17 831 / 17 831 (mọi bước) |
| $\rho_k$ của hướng Frank–Wolfe | trung bình $0.8045$, nhỏ nhất $0.7907$ |
| $m^*_k$ | $=K=5$ ở 17 830 bước, $=4$ ở 1 bước |

- **Hướng Frank–Wolfe luôn bị coi là thẳng hàng kém.** $\rho_k$ luôn nằm dưới $\tau=0.9$, nên Thuật toán 2 không bước nào dùng hướng Frank–Wolfe nguyên bản. Điều này trái với Ví dụ 4.1, nơi nhiều bước không cần tăng cường.
- **Vòng lặp trong hầu như luôn chạy đủ $K$ lần.** Khác Ví dụ 4.1 (nơi $m^*=2$), ở đây độ thẳng hàng vẫn còn cải thiện được sau 4 hướng, nên số bước lặp trong bị giới hạn bởi $K$ chứ không phải ngưỡng $\delta$. Điều đó gợi ý thử $K$ lớn hơn, nhưng tôi chưa chạy thử nên chưa biết mức lợi.
- **Chi phí mỗi vòng.** Mỗi bước thêm $K-1=4$ lần gọi LMO, mỗi lần $O(n)$ trên hình hộp. Chi phí chính vẫn là hai lần tính $G$ (nhân ma trận), nên thời gian mỗi bước chỉ tăng nhẹ (khoảng $0.79$ ms so với $0.68$ ms của Thuật toán 1).
