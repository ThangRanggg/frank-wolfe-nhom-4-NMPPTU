# Thực nghiệm Frank–Wolfe cho bất đẳng thức biến phân

**Nhóm 4 · NMPPTU**

Nhóm dùng Python và Jupyter để tái lập các ví dụ số, theo dõi từng bước của thuật toán và đối chiếu với kết quả trong bài báo. Mỗi ví dụ có một thư mục riêng.

## Các ví dụ

| Ví dụ | Nội dung | Tài liệu |
|---|---|---|
| **4.1** | Theo dấu Thuật toán 1 trên hình hộp hai chiều | [Notebook](vi-du-4-1/vi-du-4-1.ipynb) · [Ghi chú từng bước](vi-du-4-1/ghi-chu.md) |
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

### Hình động vòng đầu ở n = 2

![Vòng lặp đầu của ba phương pháp](vi-du-4-2/vong-dau.gif)

[Mở GIF riêng](vi-du-4-2/vong-dau.gif)

## Cách chạy

1. Clone repo bằng tài khoản đã được cấp quyền, rồi vào thư mục dự án.

   ```bash
   git clone https://github.com/ThangRanggg/frank-wolfe-nhom-4-NMPPTU.git
   cd frank-wolfe-nhom-4-NMPPTU
   ```

2. Cài các thư viện vào môi trường Python dùng để chạy notebook.

   ```bash
   python -m pip install numpy matplotlib pillow ipykernel
   ```

3. Mở thư mục dự án trong VS Code có extension **Python** và **Jupyter**. Mở notebook từ bảng trên, chọn **Select Kernel**, chọn môi trường vừa cài thư viện rồi bấm **Run All**.

Các notebook có sẵn kết quả để xem trên GitHub. Chạy lại để thử tham số hoặc đo thời gian trên máy của bạn.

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
