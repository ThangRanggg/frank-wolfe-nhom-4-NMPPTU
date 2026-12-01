# Thực nghiệm Frank–Wolfe cho bất đẳng thức biến phân

**Nhóm 4 · NMPPTU**

Nhóm dùng Python và Jupyter để tái lập các ví dụ số, theo dõi từng bước của thuật toán và đối chiếu với kết quả trong bài báo. Mỗi ví dụ có một thư mục riêng.

## Các ví dụ

Có thể xem kết quả đã lưu ngay trên GitHub hoặc chạy lại notebook theo hướng dẫn bên dưới.

| Ví dụ | Nội dung | Tài liệu |
|---|---|---|
| **4.1** | Theo dấu Thuật toán 1; so sánh bổ sung với Thuật toán 2 trên hình hộp hai chiều | [Notebook](vi-du-4-1/vi-du-4-1.ipynb) · [Ghi chú Thuật toán 1](vi-du-4-1/ghi-chu.md) · [Ghi chú Thuật toán 2](vi-du-4-1/ghi-chu-thuat-toan-2.md) |
| **4.2** | So sánh Thuật toán 1, Konnov và Extragradient với Bảng 1 | [Notebook](vi-du-4-2/vi-du-4-2.ipynb) · [GIF vòng đầu ở hai chiều](vi-du-4-2/vong-dau.gif) |

## Kết quả tái lập Ví dụ 4.2

> [!IMPORTANT]
> **Konnov đạt ngưỡng sai số nhưng số vòng khác Bảng 1.** Bản Python dùng quy tắc tìm bước lùi và phép chiếu Euclid lên hộp. Cách cài đặt cụ thể của tác giả cho Bảng 1 chưa được xác nhận, nên các số vòng dưới đây là kết quả của bản minh họa. Thuật toán 1 và Extragradient khớp số vòng và sai số cuối sau làm tròn ở cả bốn kích thước.

| Số chiều | Konnov trong notebook | Konnov trong Bảng 1 |
|---:|---:|---:|
| 100 | 33 | 12 |
| 200 | 32 | 12 |
| 500 | 36 | 12 |
| 1000 | 36 | 13 |

## Cách chạy

1. Clone repo bằng tài khoản đã được cấp quyền, rồi vào thư mục dự án.

   ```bash
   git clone https://github.com/ThangRanggg/frank-wolfe-nhom-4-NMPPTU.git
   cd frank-wolfe-nhom-4-NMPPTU
   ```

2. Cài các thư viện vào môi trường Python dùng để chạy notebook.

   ```bash
   python -m pip install -r requirements.txt
   ```

3. Mở thư mục dự án trong VS Code có extension **Python** và **Jupyter**. Mở notebook từ bảng trên, chọn **Select Kernel**, chọn môi trường vừa cài thư viện rồi bấm **Run All**.

Các notebook có sẵn kết quả để xem trên GitHub. Chạy lại để thử tham số hoặc đo thời gian trên máy của bạn.

Notebook tìm `lib/` từ thư mục làm việc hiện tại hoặc thư mục cha. Mở cả thư mục repo trong VS Code và chọn đúng môi trường **Python/Anaconda** đã cài requirements. Không cần chép lại hàm thuật toán vào từng notebook.

Để chạy cả hai notebook và lưu lại bảng, đồ thị, GIF bằng đúng Python đang chọn:

```bash
python scripts/run_notebooks.py
```

Có thể chạy riêng: `python scripts/run_notebooks.py vi-du-4-2/vi-du-4-2.ipynb`.

## Thư viện dùng chung

Các ví dụ gọi `from lib import alg1, alg2, konnov, extragradient, Box`. Giao diện của mỗi thuật toán là:

```python
u_new, info = alg1.step(u, G, U, L, gamma=1.0)
```

`U` cung cấp `lmo(g)`, `project(x)` và `max_step(u, p)`. `Box` hỗ trợ cận dạng số hoặc vectơ; `max_step` tính theo hướng thực tế, kể cả hướng tăng cường có cỡ bước biên khác 1. Ví dụ 4.1 dùng `Box(-1, 1)`, Ví dụ 4.2 dùng `Box(0, upper)`.

`lib.runner.run` dùng nghiệm tham chiếu để đo sai số, lưu cả điểm đầu lẫn điểm cập nhật cuối và phân biệt `converged`, `max_iterations`, `stagnated`, `algorithm_stop`. Bộ chạy này dành cho thực nghiệm biết nghiệm; khi chưa biết nghiệm cần chọn tiêu chuẩn chứng nhận riêng, chẳng hạn FW gap.

| Thành phần | Trạng thái |
|---|---|
| `alg1`, `alg2`, `Box` | Dùng trong notebook 4.1; `alg1` và `Box` cũng dùng trong 4.2 |
| `extragradient` | Dùng bước `alpha=0.18` trong Ví dụ 4.2 |
| `konnov` | Bản minh họa với tìm bước lùi, giữ kết quả 33/32/36/36 vòng của notebook cũ |
| `Simplex`, `yan31`, `yan32` | Còn là khung `NotImplementedError`, chưa dùng trong hai ví dụ này |

Ví dụ 4.1 đạt ngưỡng $10^{-9}$ sau 256 bước với Thuật toán 1 và 198 bước với Thuật toán 2 (`K=5`, `tau=0.9`, `delta=1e-3`). Đối chiếu Ví dụ 4.2 giữ nguyên số vòng: Thuật toán 1 là 22/22/23/24, Extragradient là 108/112/116/119 tương ứng `n=100/200/500/1000`. Thời gian gồm vòng giải và ghi lịch sử, phụ thuộc máy và khác cách triển khai MATLAB trong bài báo.

Kiểm tra các kết quả tham chiếu, hình học của Box và điều kiện dừng:

```bash
python -m unittest discover -s tests -v
```

`code_Frank-Wolfe.py` là mã tham khảo trước khi tách thư viện; hai notebook hiện dùng `lib/` làm nguồn cài đặt thuật toán.

## Cách đóng góp

1. Cập nhật nhánh chính và tạo nhánh cho phần đang làm. Ví dụ dưới đây dùng nhánh cho Ví dụ 4.3.

   ```bash
   git switch main
   git pull --ff-only origin main
   git switch -c vi-du-4-3
   ```

2. Đặt notebook, hình và ghi chú vào thư mục tương ứng. Chạy notebook từ đầu và ghi rõ cấu hình, kết quả cùng những điểm khác bài báo.
3. Commit phần của mình, đẩy nhánh lên GitHub rồi mở **Pull Request** vào `main`. Trong mô tả, ghi ví dụ đã làm, cách chạy và kết quả đã kiểm tra.

   ```bash
   git add vi-du-4-3/
   git commit -m "Thêm thực nghiệm Ví dụ 4.3"
   git push -u origin vi-du-4-3
   ```

## Thành viên Nhóm 4

| STT | Họ và tên |
|---:|---|
| 1 | Phạm Đình Khôi |
| 2 | Phạm Vũ Đăng |
| 3 | Bùi Việt Hải |
| 4 | Ninh Viết Duy Đài |
| 5 | Hoàng Minh Hiếu |
| 6 | Giang Quang Thắng |
| 7 | Phan Đăng Hào |
| 8 | Lê Đắc Hoàng Anh |
| 9 | Phạm Tuấn Khôi |
| 10 | Âu Việt Quý |
| 11 | Nguyễn Trung Tín |
| 12 | Trần Anh Quân |

## Tài liệu tham khảo

- [Bài báo Frank–Wolfe được tái lập trong repo](https://doi.org/10.1016/j.cnsns.2026.110854)
- I. Konnov, *Combined Relaxation Methods for Variational Inequalities*, Springer, 2001. [DOI](https://doi.org/10.1007/978-3-642-56886-2)
